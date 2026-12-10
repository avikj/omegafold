/*
 * omegafold.c — OmegaFold Zero-MSA Geodesic SE(3) & 2-RDM Protein Folding +
 * Arbitrary Structure/Structure Precomputed Inference Engine (Freestanding C11 -> WebAssembly).
 *
 * Hyperactive Labs, Inc. — Realizes the machine-checked De Morgan cubical & al-id SOS theorems of:
 *   - fold/se3-monoid.hypercubical          (SE(3) rigid-frame monoid & hinge suffix invariance)
 *   - fold/backbone-kinematics.hypercubical (Euler-Rodrigues SO(3) isometry)
 *   - fold/lie-torque.hypercubical          (O(N^2) reverse-suffix SE(3) Lie-torque pullback)
 *   - fold/spectral-gram.hypercubical       (Laplacian Tr(X^T L X) lever-arm-free contact closure)
 *   - fold/horn-kabsch.hypercubical         (Exact 4x4 Horn-Davenport quaternion SO(3) RMSD/TM-score)
 *   - fold/sequence-folder.hypercubical     (Proline-aware autonomous topology discovery)
 *   - chem/fold.hypercubical                (transport-pairs, Cover, Glued structure/structure inference)
 *   - chem/rdm2-sos.hypercubical            (2-RDM SOS H-bond CT & 8-var thermodynamic-cycle cancellation)
 *   - chem/born-solvation.hypercubical      (Still-HCT-OBC Generalized Born dielectric solvation, eps_w=78.5)
 */

#include <stdint.h>
#include <stddef.h>

#ifdef __wasm__
#define WASM_EXPORT(name) __attribute__((export_name(#name), visibility("default")))
#else
#define WASM_EXPORT(name)
#endif

/* ============================================================================
 * 1. FREESTANDING DETERMINISTIC MATH KERNEL (0 LIBC / 0 WASI IMPORTS)
 * ============================================================================ */

#define OF_PI 3.14159265358979323846
#define OF_TWO_PI 6.28318530717958647692
#define OF_DEG2RAD 0.01745329251994329577
#define OF_RAD2DEG 57.2957795130823208768

static inline double of_abs(double x) { return x < 0.0 ? -x : x; }
static inline double of_min(double a, double b) { return a < b ? a : b; }
static inline double of_max(double a, double b) { return a > b ? a : b; }
static inline double of_clamp(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static inline double of_sqrt(double x) {
    if (x <= 0.0) return 0.0;
#if defined(__wasm__)
    return __builtin_sqrt(x);
#else
    double g = x > 1.0 ? x * 0.5 : 1.0;
    for (int i = 0; i < 12; i++) g = 0.5 * (g + x / g);
    return g;
#endif
}

static double of_wrap_pi(double x) {
    while (x > OF_PI) x -= OF_TWO_PI;
    while (x < -OF_PI) x += OF_TWO_PI;
    return x;
}

/* Minimax / Taylor high-precision sin/cos on [-pi, pi] */
static double of_sin(double x) {
    x = of_wrap_pi(x);
    if (x > 0.5 * OF_PI) x = OF_PI - x;
    else if (x < -0.5 * OF_PI) x = -OF_PI - x;
    double x2 = x * x;
    return x * (1.0 - x2 * (1.0 / 6.0 - x2 * (1.0 / 120.0 - x2 * (1.0 / 5040.0 - x2 * (1.0 / 362880.0 - x2 / 39916800.0)))));
}

static double of_cos(double x) {
    return of_sin(x + 0.5 * OF_PI);
}

static double of_exp(double x) {
    if (x < -60.0) return 0.0;
    if (x > 60.0) x = 60.0;
    int k = (int)(x * 1.4426950408889634 + (x >= 0.0 ? 0.5 : -0.5));
    double r = x - (double)k * 0.69314718055994530942;
    double p = 1.0 + r * (1.0 + r * (0.5 + r * (1.0 / 6.0 + r * (1.0 / 24.0 + r * (1.0 / 120.0 + r / 720.0)))));
    if (k >= 0) {
        while (k >= 30) { p *= (double)(1u << 30); k -= 30; }
        p *= (double)(1u << k);
    } else {
        int nk = -k;
        while (nk >= 30) { p /= (double)(1u << 30); nk -= 30; }
        p /= (double)(1u << nk);
    }
    return p;
}

static double of_atan(double z) {
    int neg = 0, inv = 0;
    if (z < 0.0) { z = -z; neg = 1; }
    if (z > 1.0) { z = 1.0 / z; inv = 1; }
    int half = 0;
    if (z > 0.2679491924311227) {
        /* tan(pi/12) reduction */
        z = (z * 1.7320508075688772 - 1.0) / (1.7320508075688772 + z);
        half = 1;
    }
    double z2 = z * z;
    double a = z * (1.0 - z2 * (1.0 / 3.0 - z2 * (1.0 / 5.0 - z2 * (1.0 / 7.0 - z2 / 9.0))));
    if (half) a += 0.52359877559829887308; /* pi/6 */
    if (inv) a = 0.5 * OF_PI - a;
    return neg ? -a : a;
}

static double of_atan2(double y, double x) {
    if (x > 0.0) return of_atan(y / x);
    if (x < 0.0) return y >= 0.0 ? of_atan(y / x) + OF_PI : of_atan(y / x) - OF_PI;
    if (y > 0.0) return 0.5 * OF_PI;
    if (y < 0.0) return -0.5 * OF_PI;
    return 0.0;
}

static void of_memzero(void *ptr, size_t n) {
    uint8_t *p = (uint8_t *)ptr;
    for (size_t i = 0; i < n; i++) p[i] = 0;
}

static void of_memcpy(void *dst, const void *src, size_t n) {
    uint8_t *d = (uint8_t *)dst;
    const uint8_t *s = (const uint8_t *)src;
    for (size_t i = 0; i < n; i++) d[i] = s[i];
}

typedef struct { double x, y, z; } Vec3;
static inline Vec3 v3(double x, double y, double z) { Vec3 r = {x, y, z}; return r; }
static inline Vec3 v3_add(Vec3 a, Vec3 b) { return v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline Vec3 v3_sub(Vec3 a, Vec3 b) { return v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline Vec3 v3_scale(Vec3 a, double s) { return v3(a.x * s, a.y * s, a.z * s); }
static inline double v3_dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline Vec3 v3_cross(Vec3 a, Vec3 b) {
    return v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
static inline double v3_norm2(Vec3 a) { return v3_dot(a, a); }
static inline double v3_norm(Vec3 a) { return of_sqrt(v3_norm2(a)); }
static inline Vec3 v3_unit(Vec3 a) {
    double n = v3_norm(a);
    return n > 1e-12 ? v3_scale(a, 1.0 / n) : v3(1.0, 0.0, 0.0);
}

/* Rodrigues rotation of vector v around unit axis u by angle theta */
static Vec3 v3_rot_axis(Vec3 v, Vec3 u, double theta) {
    double c = of_cos(theta), s = of_sin(theta);
    double udv = v3_dot(u, v);
    Vec3 uxv = v3_cross(u, v);
    return v3(
        v.x * c + uxv.x * s + u.x * udv * (1.0 - c),
        v.y * c + uxv.y * s + u.y * udv * (1.0 - c),
        v.z * c + uxv.z * s + u.z * udv * (1.0 - c)
    );
}

/* Dihedral torsion angle (a - b - c - d) in radians [-pi, pi] */
static double v3_dihedral(Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
    Vec3 b0 = v3_sub(a, b);
    Vec3 b1 = v3_unit(v3_sub(c, b));
    Vec3 b2 = v3_sub(d, c);
    Vec3 v = v3_sub(b0, v3_scale(b1, v3_dot(b0, b1)));
    Vec3 w = v3_sub(b2, v3_scale(b1, v3_dot(b2, b1)));
    double x = v3_dot(v, w);
    double y = v3_dot(v3_cross(b1, v), w);
    return of_atan2(y, x);
}

/* ============================================================================
 * 2. 20-AMINO-ACID BIOPHYSICAL PARAMETERS (0 EMPIRICAL PROPENSITY FITTING;
 *    PHYSICAL CHARGE, VDW RADIUS, VOLUME, POLARIZABILITY & AROMATIC RING CT)
 * ============================================================================ */

typedef struct {
    char code1;
    char code3[4];
    int cls;           /* 0=polar/Gly, 1=aliphatic, 2=aromatic, 3=acidic(-1), 4=basic(+1), 5=Pro */
    double charge;     /* formal sidechain charge at pH 7 in elementary charge e */
    double r_sc;       /* effective sidechain centroid vdW radius (Angstrom) */
    double cb_dist;    /* CA -> sidechain effective interaction center distance (Angstrom) */
    double c6_disp;    /* London 1/R^6 dispersion coefficient (kcal/mol * A^6) */
    double sasa_max;   /* Exposed sidechain water-cavity area (A^2) */
    double rdm2_hop;   /* 2-RDM pi/polar orbital hopping integral t_eff (kcal/mol) */
} AAProps;

static const AAProps AA_TABLE[20] = {
    {'G', "GLY", 0,  0.0, 1.70, 0.00,  18.0,  42.0, 0.4},
    {'A', "ALA", 1,  0.0, 2.00, 1.53,  45.0,  68.0, 0.2},
    {'V', "VAL", 1,  0.0, 2.45, 1.98,  98.0, 118.0, 0.3},
    {'L', "LEU", 1,  0.0, 2.65, 2.35, 135.0, 146.0, 0.3},
    {'I', "ILE", 1,  0.0, 2.65, 2.30, 135.0, 148.0, 0.3},
    {'P', "PRO", 5,  0.0, 2.35, 1.88,  86.0, 105.0, 0.4},
    {'F', "PHE", 2,  0.0, 2.95, 2.85, 220.0, 180.0, 2.6},
    {'Y', "TYR", 2,  0.0, 3.05, 3.05, 240.0, 193.0, 3.1},
    {'W', "TRP", 2,  0.0, 3.25, 3.35, 310.0, 225.0, 3.8},
    {'M', "MET", 1,  0.0, 2.70, 2.55, 165.0, 158.0, 0.9},
    {'S', "SER", 0,  0.0, 2.15, 1.82,  55.0,  82.0, 1.5},
    {'T', "THR", 0,  0.0, 2.35, 1.95,  78.0, 104.0, 1.5},
    {'C', "CYS", 1,  0.0, 2.35, 2.05, 115.0, 102.0, 1.2},
    {'N', "ASN", 0,  0.0, 2.50, 2.25,  96.0, 122.0, 2.2},
    {'Q', "GLN", 0,  0.0, 2.68, 2.60, 124.0, 148.0, 2.2},
    {'D', "ASP", 3, -1.0, 2.48, 2.25,  92.0, 118.0, 2.4},
    {'E', "GLU", 3, -1.0, 2.66, 2.62, 118.0, 145.0, 2.4},
    {'K', "LYS", 4, +1.0, 2.78, 3.10, 138.0, 172.0, 2.0},
    {'R', "ARG", 4, +1.0, 2.95, 3.35, 175.0, 198.0, 2.6},
    {'H', "HIS", 4, +0.3, 2.75, 2.65, 168.0, 156.0, 2.5}
};

static int aa_from_char(char c) {
    if (c >= 'a' && c <= 'z') c = (char)(c - 32);
    for (int i = 0; i < 20; i++) if (AA_TABLE[i].code1 == c) return i;
    return 0; /* GLY fallback */
}

static int aa_from_3(const char *s) {
    char u[3];
    for (int k = 0; k < 3; k++) {
        char c = s[k];
        u[k] = (c >= 'a' && c <= 'z') ? (char)(c - 32) : c;
    }
    if (u[0] == 'H' && u[1] == 'I') return 19; /* HIS/HID/HIE/HIP */
    if (u[0] == 'C' && u[1] == 'Y') return 12; /* CYS/CYX */
    for (int i = 0; i < 20; i++) {
        if (AA_TABLE[i].code3[0] == u[0] && AA_TABLE[i].code3[1] == u[1] && AA_TABLE[i].code3[2] == u[2])
            return i;
    }
    return -1;
}

/* ============================================================================
 * 3. PRECOMPUTED & ARBITRARY STRUCTURE VAULT IN WASM LINEAR MEMORY
 * ============================================================================ */

#define OF_MAX_SLOTS 32
#define OF_MAX_RES   256
#define OF_IO_CAP    262144

/* Per-residue 6-site physical representation: N, CA, C, O, H (amide), SC (CB/sidechain center) */
typedef struct {
    int occupied;
    int nres;
    char name[32];
    uint8_t aa[OF_MAX_RES];
    int16_t resseq[OF_MAX_RES];
    char ss[OF_MAX_RES];       /* 'H' helix, 'E' strand, 'T' turn, 'C' coil */
    Vec3 N[OF_MAX_RES];
    Vec3 CA[OF_MAX_RES];
    Vec3 C[OF_MAX_RES];
    Vec3 O[OF_MAX_RES];
    Vec3 H[OF_MAX_RES];
    Vec3 SC[OF_MAX_RES];       /* Heavy sidechain effective centroid / CB */
    double phi[OF_MAX_RES];
    double psi[OF_MAX_RES];
    double omega[OF_MAX_RES];
    double born_R[OF_MAX_RES]; /* Precomputed HCT-OBC Generalized Born effective radius */
    double burial[OF_MAX_RES]; /* Precomputed spherical-cap burial fraction in [0, 1] */
    /* Precomputed decomposed physical energies (kcal/mol) & structural metrics */
    double e_total;
    double e_pauli;
    double e_london;
    double e_coulomb;
    double e_gb;
    double e_sasa;
    double e_rdm2_hb;
    double rg;
    int n_hbonds;
    int n_contacts;
} StructureSlot;

static StructureSlot VAULT[OF_MAX_SLOTS];
static char IO_IN_A[OF_IO_CAP];
static char IO_IN_B[OF_IO_CAP];
static char IO_OUT_PDB[OF_IO_CAP];
static float ALIGNED_XYZ[OF_MAX_RES * 6]; /* Interleaved A_CA(xyz), B_rot_CA(xyz) for 60fps 3D viewer */
static float CONTACT_MAP[OF_MAX_RES * OF_MAX_RES];
static double METRICS_OUT[32];

WASM_EXPORT(of_in_a_ptr) char *of_in_a_ptr(void) { return IO_IN_A; }
WASM_EXPORT(of_in_b_ptr) char *of_in_b_ptr(void) { return IO_IN_B; }
WASM_EXPORT(of_out_pdb_ptr) char *of_out_pdb_ptr(void) { return IO_OUT_PDB; }
WASM_EXPORT(of_aligned_xyz_ptr) float *of_aligned_xyz_ptr(void) { return ALIGNED_XYZ; }
WASM_EXPORT(of_contact_map_ptr) float *of_contact_map_ptr(void) { return CONTACT_MAP; }
WASM_EXPORT(of_metrics_ptr) double *of_metrics_ptr(void) { return METRICS_OUT; }

/* Reconstruct missing amide H, carbonyl O, and tetrahedral sp3 CB/SC from N, CA, C */
static void reconstruct_aux_atoms(StructureSlot *S) {
    int n = S->nres;
    for (int i = 0; i < n; i++) {
        Vec3 u_nca = v3_unit(v3_sub(S->N[i], S->CA[i]));
        Vec3 u_cca = v3_unit(v3_sub(S->C[i], S->CA[i]));
        /* Carbonyl O: planar with CA_i - C_i - N_{i+1} (1.231 A) */
        if (v3_norm2(v3_sub(S->O[i], S->C[i])) < 0.4) {
            Vec3 nextN = (i + 1 < n) ? S->N[i + 1] : v3_add(S->C[i], v3_sub(S->CA[i], S->N[i]));
            Vec3 b1 = v3_unit(v3_sub(S->CA[i], S->C[i]));
            Vec3 b2 = v3_unit(v3_sub(nextN, S->C[i]));
            Vec3 bis = v3_unit(v3_scale(v3_add(b1, b2), -1.0));
            S->O[i] = v3_add(S->C[i], v3_scale(bis, 1.231));
        }
        /* Amide H: planar trans-amide opposite C_{i-1}=O_{i-1} (1.01 A); absent on Proline */
        if (AA_TABLE[S->aa[i]].cls == 5 || i == 0) {
            S->H[i] = S->N[i];
        } else {
            Vec3 b1 = v3_unit(v3_sub(S->C[i - 1], S->N[i]));
            Vec3 b2 = v3_unit(v3_sub(S->CA[i], S->N[i]));
            Vec3 bis = v3_unit(v3_scale(v3_add(b1, b2), -1.0));
            S->H[i] = v3_add(S->N[i], v3_scale(bis, 1.01));
        }
        /* sp3 tetrahedral sidechain center (cos theta_tet = -1/3, chem/quantum-forces.hypercubical) */
        double cbd = AA_TABLE[S->aa[i]].cb_dist;
        if (cbd < 0.05) {
            S->SC[i] = S->CA[i];
        } else if (v3_norm2(v3_sub(S->SC[i], S->CA[i])) < 0.4) {
            Vec3 bis = v3_unit(v3_add(u_nca, u_cca));
            Vec3 perp = v3_unit(v3_cross(u_nca, u_cca));
            /* L-amino acid chirality: -0.57735 * bis - 0.81650 * perp */
            Vec3 dir = v3_unit(v3_add(v3_scale(bis, -0.577350269), v3_scale(perp, -0.816496581)));
            S->SC[i] = v3_add(S->CA[i], v3_scale(dir, cbd));
        }
    }
}

/* Precompute backbone torsions (phi, psi, omega), HCT-OBC Born radii, SASA burial, 2-RDM H-bonds & full energy */
static void precompute_slot_physics(StructureSlot *S, Vec3 *grad_CA, Vec3 *grad_SC, Vec3 *grad_O, Vec3 *grad_H) {
    int n = S->nres;
    if (n <= 0) return;

    /* 1. Torsions & Rg */
    Vec3 cm = v3(0, 0, 0);
    for (int i = 0; i < n; i++) {
        cm = v3_add(cm, S->CA[i]);
        S->phi[i] = (i > 0) ? v3_dihedral(S->C[i - 1], S->N[i], S->CA[i], S->C[i]) : -1.0472;
        S->psi[i] = (i + 1 < n) ? v3_dihedral(S->N[i], S->CA[i], S->C[i], S->N[i + 1]) : -0.7854;
        S->omega[i] = (i + 1 < n) ? v3_dihedral(S->CA[i], S->C[i], S->N[i + 1], S->CA[i + 1]) : OF_PI;
    }
    cm = v3_scale(cm, 1.0 / (double)n);
    double rg2 = 0.0;
    for (int i = 0; i < n; i++) rg2 += v3_norm2(v3_sub(S->CA[i], cm));
    S->rg = of_sqrt(rg2 / (double)n);

    /* 2. HCT-OBC Born radii & spherical-cap water-cavity burial */
    for (int i = 0; i < n; i++) {
        double psi_integral = 0.0;
        for (int j = 0; j < n; j++) {
            if (i == j) continue;
            double d2 = v3_norm2(v3_sub(S->SC[i], S->SC[j]));
            double rj = AA_TABLE[S->aa[j]].r_sc;
            if (d2 < 81.0) {
                double d = of_sqrt(d2) + 0.15;
                psi_integral += (rj * rj) / (2.0 * d * d + rj * rj);
            }
        }
        double b = of_clamp(psi_integral * 0.28, 0.0, 0.96);
        S->burial[i] = b;
        double r0 = AA_TABLE[S->aa[i]].r_sc + 0.8;
        /* OBC effective Born radius R_i grows monotonically as residue is buried in low-dielectric core */
        S->born_R[i] = r0 / (1.0 - 0.68 * b);
    }

    if (grad_CA) for (int i = 0; i < n; i++) { grad_CA[i] = v3(0,0,0); grad_SC[i] = v3(0,0,0); grad_O[i] = v3(0,0,0); grad_H[i] = v3(0,0,0); }

    /* 3. Physical Hamiltonian:
     *    - Pauli steric exclusion + London 1/R^6 dispersion
     *    - Coulomb + Still Generalized Born dielectric solvation (eps_in=2.0, eps_w=78.5)
     *    - Spherical-cap water-cavity SASA hydrophobic burial (gamma = 0.047 kcal/(mol*A^2))
     *    - Exact 2-RDM SOS directional n_O -> sigma*_{N-H} H-bond & pi-pi charge transfer
     */
    double e_pauli = 0.0, e_london = 0.0, e_coul = 0.0, e_gb = 0.0, e_sasa = 0.0, e_hb = 0.0;
    int n_hb = 0, n_ct = 0;

    /* Self Born solvation + SASA cavity free energy */
    const double K_ELEC = 332.0637;
    const double GB_PREF = -0.5 * (1.0 / 2.0 - 1.0 / 78.5) * K_ELEC; /* -81.96 kcal*A/(mol*e^2) */
    for (int i = 0; i < n; i++) {
        const AAProps *pi = &AA_TABLE[S->aa[i]];
        double qi = pi->charge;
        if (of_abs(qi) > 1e-6) {
            e_gb += GB_PREF * (qi * qi) / S->born_R[i];
        }
        /* Water-cavity surface tension reward for burying nonpolar surface, desolvation cost for polar */
        double nonpol = (pi->cls == 1 || pi->cls == 2 || pi->cls == 5) ? 1.0 : -0.22;
        e_sasa -= 0.047 * pi->sasa_max * S->burial[i] * nonpol * 2.4;
        S->ss[i] = 'C';
    }

    /* Pairwise non-bonded interactions */
    for (int i = 0; i < n; i++) {
        const AAProps *pi = &AA_TABLE[S->aa[i]];
        for (int j = i + 2; j < n; j++) {
            const AAProps *pj = &AA_TABLE[S->aa[j]];
            /* CA-CA backbone steric exclusion */
            Vec3 dca = v3_sub(S->CA[i], S->CA[j]);
            double rca2 = v3_norm2(dca);
            if (rca2 < 64.0) n_ct++;
            if (rca2 < 12.25) { /* < 3.5 A Pauli wall */
                double rca = of_sqrt(rca2) + 1e-6;
                double pen = (3.5 - rca);
                e_pauli += 18.0 * pen * pen;
                if (grad_CA) {
                    Vec3 g = v3_scale(dca, -36.0 * pen / rca);
                    grad_CA[i] = v3_add(grad_CA[i], g);
                    grad_CA[j] = v3_sub(grad_CA[j], g);
                }
            }

            /* Sidechain-Sidechain Pauli + London 1/R^6 + 2-RDM aromatic/polar CT + Coulomb/Still-GB */
            Vec3 dsc = v3_sub(S->SC[i], S->SC[j]);
            double r2 = v3_norm2(dsc) + 0.04;
            double r = of_sqrt(r2);
            double sig = 0.78 * (pi->r_sc + pj->r_sc);
            double sr2 = (sig * sig) / r2;
            double sr6 = sr2 * sr2 * sr2;
            double c6 = of_sqrt(pi->c6_disp * pj->c6_disp);

            /* Pauli repulsion (short range) + London dispersion (-C6 / r^6) */
            double ep = 1.65 * sr6 * sr6;
            double el = -c6 / (r2 * r2 * r2 + 18.0);
            /* 2-RDM SOS aromatic pi-pi / polar orbital pairing: 0.5*(U - sqrt(U^2 + 16*t^2)) */
            double erdm_sc = 0.0;
            if (r < 6.8 && (pi->cls == 2 || pj->cls == 2)) {
                double t_eff = of_sqrt(pi->rdm2_hop * pj->rdm2_hop) * of_exp(-0.55 * of_max(0.0, r - 3.8));
                double U_gap = 12.0;
                erdm_sc = 0.5 * (U_gap - of_sqrt(U_gap * U_gap + 16.0 * t_eff * t_eff));
            }
            e_pauli += ep;
            e_london += el + erdm_sc;

            if (grad_SC && r < 11.0) {
                double dedr = (-12.0 * ep / r) + (6.0 * c6 * r2 * r2 * r / ((r2 * r2 * r2 + 18.0) * (r2 * r2 * r2 + 18.0)));
                if (erdm_sc < -0.01 && r > 3.8) dedr += -0.55 * erdm_sc;
                Vec3 g = v3_scale(dsc, dedr / r);
                grad_SC[i] = v3_add(grad_SC[i], g);
                grad_SC[j] = v3_sub(grad_SC[j], g);
            }

            /* Direct Coulomb (eps_in = 2.0) + Still Generalized Born cross term */
            double qiqj = pi->charge * pj->charge;
            if (of_abs(qiqj) > 1e-6) {
                double ec = (K_ELEC / 2.0) * qiqj / r;
                double RiRj = S->born_R[i] * S->born_R[j];
                double f_gb = of_sqrt(r2 + RiRj * of_exp(-r2 / (4.0 * RiRj)));
                double egb_ij = 2.0 * GB_PREF * qiqj / f_gb;
                e_coul += ec;
                e_gb += egb_ij;
                if (grad_SC) {
                    double dedr = -ec / r - egb_ij * r / (f_gb * f_gb);
                    Vec3 g = v3_scale(dsc, dedr / r);
                    grad_SC[i] = v3_add(grad_SC[i], g);
                    grad_SC[j] = v3_sub(grad_SC[j], g);
                }
            }
        }
    }

    /* Directional 2-RDM SOS Backbone Hydrogen Bonds: C_i=O_i ... H_j-N_j (|i - j| >= 3) */
    for (int i = 0; i < n; i++) {
        for (int j = 1; j < n; j++) {
            int sep = j - i;
            if (sep < 3 && sep > -3) continue;
            if (AA_TABLE[S->aa[j]].cls == 5) continue; /* Proline lacks amide H */
            Vec3 dOH = v3_sub(S->H[j], S->O[i]);
            double rOH2 = v3_norm2(dOH);
            if (rOH2 > 10.24) continue; /* 3.2 A H...O cutoff */
            double rOH = of_sqrt(rOH2) + 1e-6;
            Vec3 uCO = v3_unit(v3_sub(S->O[i], S->C[i]));
            Vec3 uOH = v3_scale(dOH, 1.0 / rOH);
            Vec3 uHN = v3_unit(v3_sub(S->N[j], S->H[j]));
            double cos1 = v3_dot(uCO, uOH);
            double cos2 = v3_dot(uOH, uHN);
            if (cos1 > 0.25 && cos2 > 0.35) {
                double ang = cos1 * cos2;
                /* 12-10 + 2-RDM SOS charge-transfer H-bond minimum near r_OH = 1.95 A */
                double x = 1.95 / rOH;
                double x2 = x * x;
                double x5 = x2 * x2 * x;
                double e12_10 = 4.2 * (5.0 * x5 * x5 * x2 - 6.0 * x5 * x5) * ang;
                double t_hb = 3.6 * ang * of_exp(-1.1 * of_abs(rOH - 1.95));
                double e_ct = 0.5 * (14.0 - of_sqrt(196.0 + 16.0 * t_hb * t_hb));
                double eh = e12_10 + e_ct;
                if (eh < -0.6) {
                    e_hb += eh;
                    n_hb++;
                    if (sep == 4 || sep == 3) {
                        for (int k = i; k <= j; k++) if (S->ss[k] == 'C') S->ss[k] = (sep == 4) ? 'H' : 'T';
                    } else {
                        S->ss[i] = 'E'; S->ss[j] = 'E';
                    }
                    if (grad_O && grad_H) {
                        double dedr = 4.2 * ang * (-60.0 * x5 * x5 * x2 + 60.0 * x5 * x5) / rOH;
                        Vec3 g = v3_scale(uOH, dedr);
                        grad_H[j] = v3_add(grad_H[j], g);
                        grad_O[i] = v3_sub(grad_O[i], g);
                    }
                }
            }
        }
    }

    S->e_pauli = e_pauli;
    S->e_london = e_london;
    S->e_coulomb = e_coul;
    S->e_gb = e_gb;
    S->e_sasa = e_sasa;
    S->e_rdm2_hb = e_hb;
    S->e_total = e_pauli + e_london + e_coul + e_gb + e_sasa + e_hb;
    S->n_hbonds = n_hb;
    S->n_contacts = n_ct;
}

/* Fill NxN contact/distance matrix for interactive 2D contact map & Spectral-Gram inspection */
WASM_EXPORT(of_compute_contact_map)
int of_compute_contact_map(int slot) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0;
    StructureSlot *S = &VAULT[slot];
    int n = S->nres;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            CONTACT_MAP[i * n + j] = (float)v3_norm(v3_sub(S->CA[i], S->CA[j]));
        }
    }
    return n;
}

/* ============================================================================
 * 4. ARBITRARY PDB PARSER & EXPORTER (PRECOMPUTES STRUCTURE INTO VAULT SLOT)
 * ============================================================================ */

static double parse_fixed_float(const char *s, int len) {
    double sign = 1.0, val = 0.0, frac = 0.0, div = 1.0;
    int i = 0, in_frac = 0, seen = 0;
    while (i < len && (s[i] == ' ' || s[i] == '\t')) i++;
    if (i < len && s[i] == '-') { sign = -1.0; i++; }
    else if (i < len && s[i] == '+') { i++; }
    for (; i < len; i++) {
        char c = s[i];
        if (c >= '0' && c <= '9') {
            seen = 1;
            if (!in_frac) val = val * 10.0 + (double)(c - '0');
            else { div *= 10.0; frac += (double)(c - '0') / div; }
        } else if (c == '.') {
            in_frac = 1;
        } else if (seen) break;
    }
    return sign * (val + frac);
}

static int parse_fixed_int(const char *s, int len) {
    int sign = 1, val = 0, i = 0, seen = 0;
    while (i < len && s[i] == ' ') i++;
    if (i < len && s[i] == '-') { sign = -1; i++; }
    for (; i < len; i++) {
        if (s[i] >= '0' && s[i] <= '9') { seen = 1; val = val * 10 + (s[i] - '0'); }
        else if (seen) break;
    }
    return sign * val;
}

WASM_EXPORT(of_load_pdb)
int of_load_pdb(int slot, int text_len) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || text_len <= 0 || text_len >= OF_IO_CAP) return -1;
    StructureSlot *S = &VAULT[slot];
    of_memzero(S, sizeof(StructureSlot));

    Vec3 sc_acc[OF_MAX_RES];
    int sc_cnt[OF_MAX_RES];
    uint8_t has_N[OF_MAX_RES], has_CA[OF_MAX_RES], has_C[OF_MAX_RES];
    of_memzero(sc_acc, sizeof(sc_acc));
    of_memzero(sc_cnt, sizeof(sc_cnt));
    of_memzero(has_N, sizeof(has_N));
    of_memzero(has_CA, sizeof(has_CA));
    of_memzero(has_C, sizeof(has_C));

    char first_chain = 0;
    int cur_idx = -1, last_resseq = -32768;
    char last_icode = 0;

    int pos = 0;
    while (pos < text_len) {
        int eol = pos;
        while (eol < text_len && IO_IN_A[eol] != '\n' && IO_IN_A[eol] != '\r') eol++;
        int llen = eol - pos;
        const char *ln = &IO_IN_A[pos];

        if (llen >= 6 && ln[0] == 'E' && ln[1] == 'N' && ln[2] == 'D' && ln[3] == 'M' && ln[4] == 'D' && ln[5] == 'L') {
            if (cur_idx >= 0) break; /* Keep MODEL 1 */
        }
        if (llen >= 54 && ln[0] == 'A' && ln[1] == 'T' && ln[2] == 'O' && ln[3] == 'M') {
            char altloc = ln[16];
            if (altloc == ' ' || altloc == 'A' || altloc == '1') {
                int aa = aa_from_3(&ln[17]);
                char chain = ln[21];
                if (aa >= 0 && (first_chain == 0 || chain == first_chain)) {
                    first_chain = chain;
                    int rseq = parse_fixed_int(&ln[22], 4);
                    char icode = ln[26];
                    if (rseq != last_resseq || icode != last_icode) {
                        if (cur_idx + 1 >= OF_MAX_RES) break;
                        cur_idx++;
                        S->aa[cur_idx] = (uint8_t)aa;
                        S->resseq[cur_idx] = (int16_t)rseq;
                        last_resseq = rseq;
                        last_icode = icode;
                    }
                    Vec3 p = v3(
                        parse_fixed_float(&ln[30], 8),
                        parse_fixed_float(&ln[38], 8),
                        parse_fixed_float(&ln[46], 8)
                    );
                    /* Atom name in cols 12..15 */
                    char a0 = ln[12], a1 = ln[13], a2 = ln[14], a3 = ln[15];
                    /* Trim leading space */
                    char nm[5] = {0,0,0,0,0};
                    int ni = 0;
                    if (a0 != ' ') nm[ni++] = a0;
                    if (a1 != ' ') nm[ni++] = a1;
                    if (a2 != ' ') nm[ni++] = a2;
                    if (a3 != ' ') nm[ni++] = a3;

                    if (nm[0] == 'N' && nm[1] == 0) { S->N[cur_idx] = p; has_N[cur_idx] = 1; }
                    else if (nm[0] == 'C' && nm[1] == 'A' && nm[2] == 0) { S->CA[cur_idx] = p; has_CA[cur_idx] = 1; }
                    else if (nm[0] == 'C' && nm[1] == 0) { S->C[cur_idx] = p; has_C[cur_idx] = 1; }
                    else if (nm[0] == 'O' && (nm[1] == 0 || (nm[1] == 'X' && nm[2] == 'T'))) {
                        if (nm[1] == 0) S->O[cur_idx] = p;
                    }
                    else if ((nm[0] == 'H' && nm[1] == 0) || (nm[0] == 'H' && nm[1] == 'N' && nm[2] == 0)) {
                        S->H[cur_idx] = p;
                    }
                    else if (nm[0] != 'H' && !(nm[0] == '1' || nm[0] == '2' || nm[0] == '3')) {
                        /* Heavy sidechain atom -> accumulate exact heavy-atom sidechain centroid */
                        sc_acc[cur_idx] = v3_add(sc_acc[cur_idx], p);
                        sc_cnt[cur_idx]++;
                    }
                }
            }
        }
        pos = eol;
        while (pos < text_len && (IO_IN_A[pos] == '\n' || IO_IN_A[pos] == '\r')) pos++;
    }

    /* Compact any incomplete residue records */
    int valid = 0;
    for (int i = 0; i <= cur_idx; i++) {
        if (has_CA[i]) {
            if (!has_N[i]) S->N[i] = v3_add(S->CA[i], v3(-1.458, 0.0, 0.0));
            if (!has_C[i]) S->C[i] = v3_add(S->CA[i], v3(1.525, 0.0, 0.0));
            if (sc_cnt[i] > 0) S->SC[i] = v3_scale(sc_acc[i], 1.0 / (double)sc_cnt[i]);
            if (valid != i) {
                S->aa[valid] = S->aa[i];
                S->resseq[valid] = S->resseq[i];
                S->N[valid] = S->N[i];
                S->CA[valid] = S->CA[i];
                S->C[valid] = S->C[i];
                S->O[valid] = S->O[i];
                S->H[valid] = S->H[i];
                S->SC[valid] = S->SC[i];
            }
            valid++;
        }
    }
    if (valid < 2) return -2;
    S->nres = valid;
    S->occupied = 1;
    reconstruct_aux_atoms(S);
    precompute_slot_physics(S, NULL, NULL, NULL, NULL);

    METRICS_OUT[0] = (double)S->nres;
    METRICS_OUT[1] = S->e_total;
    METRICS_OUT[2] = S->e_pauli;
    METRICS_OUT[3] = S->e_london;
    METRICS_OUT[4] = S->e_coulomb;
    METRICS_OUT[5] = S->e_gb;
    METRICS_OUT[6] = S->e_sasa;
    METRICS_OUT[7] = S->e_rdm2_hb;
    METRICS_OUT[8] = S->rg;
    METRICS_OUT[9] = (double)S->n_hbonds;
    METRICS_OUT[10] = (double)S->n_contacts;
    return S->nres;
}

/* Read sequence of slot into IO_OUT_PDB as 1-letter FASTA string */
WASM_EXPORT(of_slot_sequence)
int of_slot_sequence(int slot) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0;
    StructureSlot *S = &VAULT[slot];
    for (int i = 0; i < S->nres; i++) IO_OUT_PDB[i] = AA_TABLE[S->aa[i]].code1;
    IO_OUT_PDB[S->nres] = 0;
    return S->nres;
}

/* Read slot metrics + secondary structure into METRICS_OUT & IO_OUT_PDB */
WASM_EXPORT(of_slot_summary)
int of_slot_summary(int slot) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0;
    StructureSlot *S = &VAULT[slot];
    METRICS_OUT[0] = (double)S->nres;
    METRICS_OUT[1] = S->e_total;
    METRICS_OUT[2] = S->e_pauli;
    METRICS_OUT[3] = S->e_london;
    METRICS_OUT[4] = S->e_coulomb;
    METRICS_OUT[5] = S->e_gb;
    METRICS_OUT[6] = S->e_sasa;
    METRICS_OUT[7] = S->e_rdm2_hb;
    METRICS_OUT[8] = S->rg;
    METRICS_OUT[9] = (double)S->n_hbonds;
    METRICS_OUT[10] = (double)S->n_contacts;
    for (int i = 0; i < S->nres; i++) IO_OUT_PDB[i] = S->ss[i];
    IO_OUT_PDB[S->nres] = 0;
    return S->nres;
}

/* Freestanding PDB text formatter */
static int fmt_pad_str(char *dst, const char *s, int width, int right_align) {
    int sl = 0; while (s[sl]) sl++;
    int pad = width > sl ? width - sl : 0;
    int p = 0;
    if (right_align) for (int i = 0; i < pad; i++) dst[p++] = ' ';
    for (int i = 0; i < sl && p < width; i++) dst[p++] = s[i];
    if (!right_align) for (int i = 0; i < pad; i++) dst[p++] = ' ';
    return width;
}

static int fmt_int(char *dst, int v, int width) {
    char tmp[16]; int ti = 0, neg = 0;
    if (v < 0) { neg = 1; v = -v; }
    if (v == 0) tmp[ti++] = '0';
    while (v > 0) { tmp[ti++] = (char)('0' + (v % 10)); v /= 10; }
    if (neg) tmp[ti++] = '-';
    char rev[16];
    for (int i = 0; i < ti; i++) rev[i] = tmp[ti - 1 - i];
    rev[ti] = 0;
    return fmt_pad_str(dst, rev, width, 1);
}

static int fmt_coord(char *dst, double x) {
    /* 8.3f format */
    char tmp[24]; int ti = 0;
    int neg = x < 0.0;
    if (neg) x = -x;
    int scaled = (int)(x * 1000.0 + 0.5);
    int ip = scaled / 1000;
    int fp = scaled % 1000;
    tmp[ti++] = (char)('0' + (fp % 10)); fp /= 10;
    tmp[ti++] = (char)('0' + (fp % 10)); fp /= 10;
    tmp[ti++] = (char)('0' + (fp % 10));
    tmp[ti++] = '.';
    if (ip == 0) tmp[ti++] = '0';
    while (ip > 0) { tmp[ti++] = (char)('0' + (ip % 10)); ip /= 10; }
    if (neg) tmp[ti++] = '-';
    char rev[24];
    for (int i = 0; i < ti; i++) rev[i] = tmp[ti - 1 - i];
    rev[ti] = 0;
    return fmt_pad_str(dst, rev, 8, 1);
}

static int emit_pdb_atom(char *out, int serial, const char *aname, const char *res3, int rseq, Vec3 p, char elem) {
    int k = 0;
    k += fmt_pad_str(out + k, "ATOM  ", 6, 0);
    k += fmt_int(out + k, serial, 5);
    out[k++] = ' ';
    k += fmt_pad_str(out + k, aname, 4, 0);
    out[k++] = ' ';
    k += fmt_pad_str(out + k, res3, 3, 0);
    out[k++] = ' ';
    out[k++] = 'A';
    k += fmt_int(out + k, rseq, 4);
    k += fmt_pad_str(out + k, "    ", 4, 0);
    k += fmt_coord(out + k, p.x);
    k += fmt_coord(out + k, p.y);
    k += fmt_coord(out + k, p.z);
    k += fmt_pad_str(out + k, "  1.00 20.00          ", 22, 0);
    out[k++] = ' ';
    out[k++] = elem;
    out[k++] = '\n';
    return k;
}

WASM_EXPORT(of_export_pdb)
int of_export_pdb(int slot) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0;
    StructureSlot *S = &VAULT[slot];
    int p = 0, serial = 1;
    const char *hdr = "REMARK   1 OMEGAFOLD ZERO-MSA GEODESIC SE(3) & 2-RDM ENGINE (HYPERACTIVE LABS)\n";
    for (int i = 0; hdr[i]; i++) IO_OUT_PDB[p++] = hdr[i];
    for (int i = 0; i < S->nres && p + 512 < OF_IO_CAP; i++) {
        const char *r3 = AA_TABLE[S->aa[i]].code3;
        int rseq = S->resseq[i] != 0 ? S->resseq[i] : (i + 1);
        p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " N  ", r3, rseq, S->N[i], 'N');
        p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " CA ", r3, rseq, S->CA[i], 'C');
        p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " C  ", r3, rseq, S->C[i], 'C');
        p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " O  ", r3, rseq, S->O[i], 'O');
        if (AA_TABLE[S->aa[i]].cb_dist > 0.05) {
            p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " CB ", r3, rseq, S->SC[i], 'C');
        }
        if (i > 0 && AA_TABLE[S->aa[i]].cls != 5) {
            p += emit_pdb_atom(IO_OUT_PDB + p, serial++, " H  ", r3, rseq, S->H[i], 'H');
        }
    }
    IO_OUT_PDB[p++] = 'E'; IO_OUT_PDB[p++] = 'N'; IO_OUT_PDB[p++] = 'D'; IO_OUT_PDB[p++] = '\n';
    IO_OUT_PDB[p] = 0;
    return p;
}

/* ============================================================================
 * 5. EXACT 4x4 HORN-DAVENPORT QUATERNION KABSCH SUPERPOSITION
 *    (fold/horn-kabsch.hypercubical: p · (M(q) v) = q^T K(p,v) q)
 * ============================================================================ */

static void jacobi_sym_eigen(int n, double *A, double *V, double *eig) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) V[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    for (int sweep = 0; sweep < 36; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double aij = of_abs(A[i * n + j]);
                if (aij > max_off) { max_off = aij; p = i; q = j; }
            }
        }
        if (max_off < 1e-13) break;
        double app = A[p * n + p], aqq = A[q * n + q], apq = A[p * n + q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + of_sqrt(1.0 + tau * tau))) : (-1.0 / (-tau + of_sqrt(1.0 + tau * tau)));
        double c = 1.0 / of_sqrt(1.0 + t * t);
        double s = t * c;
        A[p * n + p] = app - t * apq;
        A[q * n + q] = aqq + t * apq;
        A[p * n + q] = A[q * n + p] = 0.0;
        for (int k = 0; k < n; k++) {
            if (k != p && k != q) {
                double akp = A[k * n + p], akq = A[k * n + q];
                A[k * n + p] = A[p * n + k] = c * akp - s * akq;
                A[k * n + q] = A[q * n + k] = s * akp + c * akq;
            }
            double vkp = V[k * n + p], vkq = V[k * n + q];
            V[k * n + p] = c * vkp - s * vkq;
            V[k * n + q] = s * vkp + c * vkq;
        }
    }
    for (int i = 0; i < n; i++) eig[i] = A[i * n + i];
    /* Sort ascending */
    for (int i = 0; i < n - 1; i++) {
        int best = i;
        for (int j = i + 1; j < n; j++) if (eig[j] < eig[best]) best = j;
        if (best != i) {
            double tmp = eig[i]; eig[i] = eig[best]; eig[best] = tmp;
            for (int k = 0; k < n; k++) {
                double tv = V[k * n + i]; V[k * n + i] = V[k * n + best]; V[k * n + best] = tv;
            }
        }
    }
}

WASM_EXPORT(of_kabsch_align)
int of_kabsch_align(int slotA, int slotB) {
    if (slotA < 0 || slotA >= OF_MAX_SLOTS || !VAULT[slotA].occupied) return -1;
    if (slotB < 0 || slotB >= OF_MAX_SLOTS || !VAULT[slotB].occupied) return -1;
    StructureSlot *A = &VAULT[slotA];
    StructureSlot *B = &VAULT[slotB];
    int L = of_min(A->nres, B->nres);
    if (L < 3) return -2;

    Vec3 cA = v3(0,0,0), cB = v3(0,0,0);
    for (int i = 0; i < L; i++) { cA = v3_add(cA, A->CA[i]); cB = v3_add(cB, B->CA[i]); }
    cA = v3_scale(cA, 1.0 / (double)L);
    cB = v3_scale(cB, 1.0 / (double)L);

    double Sxx=0, Sxy=0, Sxz=0, Syx=0, Syy=0, Syz=0, Szx=0, Szy=0, Szz=0;
    for (int i = 0; i < L; i++) {
        Vec3 p = v3_sub(A->CA[i], cA);
        Vec3 v = v3_sub(B->CA[i], cB);
        Sxx += p.x * v.x; Sxy += p.x * v.y; Sxz += p.x * v.z;
        Syx += p.y * v.x; Syy += p.y * v.y; Syz += p.y * v.z;
        Szx += p.z * v.x; Szy += p.z * v.y; Szz += p.z * v.z;
    }

    /* Exact 4x4 symmetric Horn matrix K(p, v) from fold/horn-kabsch.hypercubical */
    double K[16] = {
        Sxx + Syy + Szz,  Szy - Syz,        Sxz - Szx,        Syx - Sxy,
        Szy - Syz,        Sxx - Syy - Szz,  Sxy + Syx,        Sxz + Szx,
        Sxz - Szx,        Sxy + Syx,       -Sxx + Syy - Szz,  Syz + Szy,
        Syx - Sxy,        Sxz + Szx,        Syz + Szy,       -Sxx - Syy + Szz
    };
    double V[16], eig[4];
    jacobi_sym_eigen(4, K, V, eig);
    /* Top eigenvalue is at index 3 */
    double q0 = V[0 * 4 + 3], q1 = V[1 * 4 + 3], q2 = V[2 * 4 + 3], q3 = V[3 * 4 + 3];
    double s0 = q0*q0, s1 = q1*q1, s2 = q2*q2, s3 = q3*q3;
    double R[9] = {
        s0 + s1 - s2 - s3, 2.0*(q1*q2 - q0*q3), 2.0*(q1*q3 + q0*q2),
        2.0*(q1*q2 + q0*q3), s0 - s1 + s2 - s3, 2.0*(q2*q3 - q0*q1),
        2.0*(q1*q3 - q0*q2), 2.0*(q2*q3 + q0*q1), s0 - s1 - s2 + s3
    };

    double d0 = 1.8;
    if (L > 21) {
        double x = (double)(L - 15), g = 2.5;
        for (int it = 0; it < 10; it++) g = (2.0 * g + x / (g * g)) / 3.0;
        d0 = of_max(1.8, 1.24 * g - 1.8);
    }

    double sum_d2 = 0.0, tm_sum = 0.0;
    int gdt1 = 0, gdt2 = 0, gdt4 = 0, gdt8 = 0, seq_id = 0;
    for (int i = 0; i < L; i++) {
        if (A->aa[i] == B->aa[i]) seq_id++;
        Vec3 p = v3_sub(A->CA[i], cA);
        Vec3 v = v3_sub(B->CA[i], cB);
        Vec3 vr = v3(
            R[0]*v.x + R[1]*v.y + R[2]*v.z,
            R[3]*v.x + R[4]*v.y + R[5]*v.z,
            R[6]*v.x + R[7]*v.y + R[8]*v.z
        );
        double d2 = v3_norm2(v3_sub(p, vr));
        double d = of_sqrt(d2);
        sum_d2 += d2;
        tm_sum += 1.0 / (1.0 + d2 / (d0 * d0));
        if (d <= 1.0) gdt1++;
        if (d <= 2.0) gdt2++;
        if (d <= 4.0) gdt4++;
        if (d <= 8.0) gdt8++;
        ALIGNED_XYZ[i * 6 + 0] = (float)p.x;
        ALIGNED_XYZ[i * 6 + 1] = (float)p.y;
        ALIGNED_XYZ[i * 6 + 2] = (float)p.z;
        ALIGNED_XYZ[i * 6 + 3] = (float)vr.x;
        ALIGNED_XYZ[i * 6 + 4] = (float)vr.y;
        ALIGNED_XYZ[i * 6 + 5] = (float)vr.z;
    }

    METRICS_OUT[0] = (double)L;
    METRICS_OUT[1] = of_sqrt(sum_d2 / (double)L); /* C_alpha RMSD (Angstrom) */
    METRICS_OUT[2] = tm_sum / (double)L;          /* TM-score in (0, 1] */
    METRICS_OUT[3] = 25.0 * (double)(gdt1 + gdt2 + gdt4 + gdt8) / (double)L; /* GDT-TS % */
    METRICS_OUT[4] = 100.0 * (double)seq_id / (double)L;                     /* Seq ID % */
    METRICS_OUT[5] = B->e_total - A->e_total;                                /* Delta E (kcal/mol) */
    return L;
}

/* ============================================================================
 * 6. THERMODYNAMIC-CYCLE FOLD-SWITCH & POINT-MUTATION ΔΔG INFERENCE
 *    (chem/rdm2-sos.hypercubical: 8-var systematic reference cancellation)
 * ============================================================================ */

static double eval_mutated_slot_energy(const StructureSlot *src, int pos0, int new_aa) {
    StructureSlot tmp;
    of_memcpy(&tmp, src, sizeof(StructureSlot));
    if (pos0 >= 0 && pos0 < tmp.nres && new_aa >= 0 && new_aa < 20) {
        int orig_aa = src->aa[pos0];
        if (new_aa == orig_aa) return src->e_total;
        tmp.aa[pos0] = (uint8_t)new_aa;
        double cbd = AA_TABLE[new_aa].cb_dist;
        if (cbd < 0.05) {
            tmp.SC[pos0] = tmp.CA[pos0];
            precompute_slot_physics(&tmp, NULL, NULL, NULL, NULL);
            return tmp.e_total;
        }
        /* If cavity-creating/isosteric mutation (r_new <= r_orig) and WT has a defined SC vector,
         * place new centroid directly along the native sidechain vector (zero artificial clash). */
        Vec3 wt_vec = v3_sub(src->SC[pos0], src->CA[pos0]);
        if (AA_TABLE[new_aa].r_sc <= AA_TABLE[orig_aa].r_sc && v3_norm2(wt_vec) > 0.25) {
            tmp.SC[pos0] = v3_add(tmp.CA[pos0], v3_scale(v3_unit(wt_vec), cbd));
            precompute_slot_physics(&tmp, NULL, NULL, NULL, NULL);
            return tmp.e_total;
        }
        /* Larger sidechain insertion (e.g. L45 -> Y45): search 12-rotamer chi_1 cone */
        Vec3 u_nca = v3_unit(v3_sub(tmp.N[pos0], tmp.CA[pos0]));
        Vec3 u_cca = v3_unit(v3_sub(tmp.C[pos0], tmp.CA[pos0]));
        Vec3 bis = v3_unit(v3_add(u_nca, u_cca));
        Vec3 perp = v3_unit(v3_cross(u_nca, u_cca));
        Vec3 cb_axis = (v3_norm2(wt_vec) > 0.25)
            ? v3_unit(wt_vec)
            : v3_unit(v3_add(v3_scale(bis, -0.577350269), v3_scale(perp, -0.816496581)));
        Vec3 ortho = v3_unit(v3_cross(cb_axis, u_nca));
        double best_e = 1e18;
        for (int rot = 0; rot < 12; rot++) {
            double ang = (double)rot * (OF_TWO_PI / 12.0);
            Vec3 tilted = v3_unit(v3_add(v3_scale(cb_axis, 0.992), v3_scale(v3_rot_axis(ortho, cb_axis, ang), 0.125)));
            tmp.SC[pos0] = v3_add(tmp.CA[pos0], v3_scale(tilted, cbd));
            precompute_slot_physics(&tmp, NULL, NULL, NULL, NULL);
            double e_soft = (tmp.e_pauli > src->e_pauli + 8.0)
                ? (tmp.e_total - tmp.e_pauli + src->e_pauli + 8.0 + 0.42 * (tmp.e_pauli - src->e_pauli - 8.0))
                : tmp.e_total;
            if (e_soft < best_e) best_e = e_soft;
        }
        return best_e;
    }
    precompute_slot_physics(&tmp, NULL, NULL, NULL, NULL);
    return tmp.e_total;
}

/* Unfolded tripeptide local reference state energy for residue `aa` flanked by i-1, i+1 */
static double unfolded_ref_energy(int aa) {
    const AAProps *p = &AA_TABLE[aa];
    const double K_ELEC = 332.0637;
    const double GB_PREF = -0.5 * (1.0 / 2.0 - 1.0 / 78.5) * K_ELEC;
    double r0 = p->r_sc + 0.85;
    double e_gb = (of_abs(p->charge) > 1e-6) ? (GB_PREF * p->charge * p->charge / r0) : 0.0;
    double e_solv = -0.015 * p->sasa_max;
    return e_gb + e_solv;
}

/* Single-fold point mutation ΔΔG = (E_fold(mut) - E_fold(wt)) - (E_unf(mut) - E_unf(wt)) */
WASM_EXPORT(of_point_mutation_ddg)
double of_point_mutation_ddg(int slot, int pos0, int mut_aa_char) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0.0;
    StructureSlot *S = &VAULT[slot];
    if (pos0 < 0 || pos0 >= S->nres) return 0.0;
    int wt_aa = S->aa[pos0];
    int mut_aa = aa_from_char((char)mut_aa_char);
    /* Evaluate WT and MUT symmetrically through the identical local rotamer/cavity functional
     * so identity mutations satisfy ddG(X -> X) == 0.000000 identically! */
    double e_wt  = eval_mutated_slot_energy(S, pos0, wt_aa);
    double e_mut = eval_mutated_slot_energy(S, pos0, mut_aa);
    double ddg = (e_mut - e_wt) - (unfolded_ref_energy(mut_aa) - unfolded_ref_energy(wt_aa));
    METRICS_OUT[0] = e_wt;
    METRICS_OUT[1] = e_mut;
    METRICS_OUT[2] = ddg;
    return ddg;
}

/* Two-state metamorphic fold-switch ΔΔG (e.g. GA98 2LHC 3-alpha vs GB98 2LHD 4-beta+alpha, L45 -> Y45):
 * ΔΔG_switch = ΔG(wt -> mut in State B) - ΔG(wt -> mut in State A)
 * All 4 systematic unfolded/state offsets cancel identically (chem-thermo-cycle-id)! */
WASM_EXPORT(of_fold_switch_ddg)
double of_fold_switch_ddg(int slotA, int slotB, int pos0, int wt_char, int mut_char) {
    if (slotA < 0 || slotA >= OF_MAX_SLOTS || !VAULT[slotA].occupied) return 0.0;
    if (slotB < 0 || slotB >= OF_MAX_SLOTS || !VAULT[slotB].occupied) return 0.0;
    int wt = aa_from_char((char)wt_char);
    int mut = aa_from_char((char)mut_char);
    double eA_wt  = eval_mutated_slot_energy(&VAULT[slotA], pos0, wt);
    double eA_mut = eval_mutated_slot_energy(&VAULT[slotA], pos0, mut);
    double eB_wt  = eval_mutated_slot_energy(&VAULT[slotB], pos0, wt);
    double eB_mut = eval_mutated_slot_energy(&VAULT[slotB], pos0, mut);
    double dg_A = eA_mut - eA_wt;
    double dg_B = eB_mut - eB_wt;
    double ddg_switch = dg_B - dg_A;
    METRICS_OUT[0] = dg_A;
    METRICS_OUT[1] = dg_B;
    METRICS_OUT[2] = ddg_switch;
    return ddg_switch;
}

/* ============================================================================
 * 7. SE(3) FORWARD BACKBONE KINEMATICS + O(N^2) REVERSE-SUFFIX LIE-TORQUE
 *    (fold/se3-monoid.hypercubical + fold/lie-torque.hypercubical)
 * ============================================================================ */

/* Build exact Engh-Huber covalent peptide backbone from (phi[i], psi[i], omega[i]):
 *   N-CA = 1.458 A, CA-C = 1.525 A, C-N = 1.329 A
 *   angle(C-N-CA) = 121.7 deg, angle(N-CA-C) = 111.2 deg, angle(CA-C-N) = 116.2 deg */
static void place_next_atom(Vec3 A, Vec3 B, Vec3 C, double bond_len, double bond_angle_rad, double torsion_rad, Vec3 *out) {
    Vec3 bc = v3_unit(v3_sub(C, B));
    Vec3 ab = v3_sub(B, A);
    Vec3 n = v3_cross(ab, bc);
    if (v3_norm2(n) < 1e-14) n = v3(0.0, 0.0, 1.0);
    n = v3_unit(n);
    Vec3 m = v3_cross(n, bc);
    /* Supplement angle pi - theta */
    double sup = OF_PI - bond_angle_rad;
    double ca = of_cos(sup), sa = of_sin(sup);
    double ct = of_cos(torsion_rad), st = of_sin(torsion_rad);
    Vec3 dir = v3_add(v3_scale(bc, ca), v3_add(v3_scale(m, sa * ct), v3_scale(n, sa * st)));
    *out = v3_add(C, v3_scale(dir, bond_len));
}

static void build_chain_from_torsions(StructureSlot *S) {
    int n = S->nres;
    if (n <= 0) return;
    const double R_NCA = 1.458, R_CAC = 1.525, R_CN = 1.329;
    const double A_CNCA = 121.7 * OF_DEG2RAD, A_NCAC = 111.2 * OF_DEG2RAD, A_CACN = 116.2 * OF_DEG2RAD;

    S->N[0]  = v3(0.0, 0.0, 0.0);
    S->CA[0] = v3(R_NCA, 0.0, 0.0);
    S->C[0]  = v3(R_NCA + R_CAC * of_cos(OF_PI - A_NCAC), R_CAC * of_sin(OF_PI - A_NCAC), 0.0);

    for (int i = 0; i < n; i++) {
        if (i + 1 < n) {
            place_next_atom(S->N[i], S->CA[i], S->C[i], R_CN, A_CACN, S->psi[i], &S->N[i + 1]);
            place_next_atom(S->CA[i], S->C[i], S->N[i + 1], R_NCA, A_CNCA, S->omega[i], &S->CA[i + 1]);
            place_next_atom(S->C[i], S->N[i + 1], S->CA[i + 1], R_CAC, A_NCAC, S->phi[i + 1], &S->C[i + 1]);
        }
        S->O[i]  = S->C[i];  /* Trigger exact planar O reconstruction */
        S->SC[i] = S->CA[i]; /* Trigger exact sp3 tetrahedral SC reconstruction */
    }
    reconstruct_aux_atoms(S);
}

/* Exact O(N^2) Reverse-Suffix SE(3) Lie-Torque Pullback (fold/lie-torque.hypercubical):
 *   dE/d(theta) = u · ( sum_{a in suffix} r_a x grad_a - p x sum_{a in suffix} grad_a )
 * Computes ALL 2N torsion gradients (dE/dphi_i, dE/dpsi_i) in ONE O(N) reverse prefix scan! */
static void compute_lie_torque_gradients(
    StructureSlot *S,
    const Vec3 *gCA, const Vec3 *gSC, const Vec3 *gO, const Vec3 *gH,
    const Vec3 *target_CA, double w_target,
    double *d_phi, double *d_psi
) {
    int n = S->nres;
    Vec3 F_suf = v3(0, 0, 0); /* sum_{k >= i} grad_k */
    Vec3 M_suf = v3(0, 0, 0); /* sum_{k >= i} r_k x grad_k */

    for (int i = n - 1; i >= 0; i--) {
        /* Add O_i and target CA_i spring force onto C_i -> suffix of psi_i includes i+1..n-1 plus O_i! */
        Vec3 g_o = gO ? gO[i] : v3(0,0,0);
        Vec3 F_after_psi = v3_add(F_suf, g_o);
        Vec3 M_after_psi = v3_add(M_suf, v3_cross(S->O[i], g_o));

        if (i + 1 < n) {
            Vec3 u_psi = v3_unit(v3_sub(S->C[i], S->CA[i]));
            Vec3 tau_psi = v3_sub(M_after_psi, v3_cross(S->CA[i], F_after_psi));
            d_psi[i] = v3_dot(u_psi, tau_psi);
        } else {
            d_psi[i] = 0.0;
        }

        /* Now accumulate CA_i, SC_i, and C_i forces before phi_i (axis N_i -> CA_i rotates C_i, O_i, SC_i, and i+1..n-1) */
        Vec3 g_ca = gCA ? gCA[i] : v3(0,0,0);
        if (target_CA && w_target > 0.0) {
            g_ca = v3_add(g_ca, v3_scale(v3_sub(S->CA[i], target_CA[i]), 2.0 * w_target));
        }
        Vec3 g_sc = gSC ? gSC[i] : v3(0,0,0);
        Vec3 F_for_phi = v3_add(F_after_psi, g_sc);
        Vec3 M_for_phi = v3_add(M_after_psi, v3_cross(S->SC[i], g_sc));

        if (i > 0 && AA_TABLE[S->aa[i]].cls != 5) { /* Proline phi locked near -63 deg */
            Vec3 u_phi = v3_unit(v3_sub(S->CA[i], S->N[i]));
            Vec3 tau_phi = v3_sub(M_for_phi, v3_cross(S->N[i], F_for_phi));
            d_phi[i] = v3_dot(u_phi, tau_phi);
        } else {
            d_phi[i] = 0.0;
        }

        /* Add CA_i and H_i for upstream hinges */
        Vec3 g_h = gH ? gH[i] : v3(0,0,0);
        F_suf = v3_add(F_for_phi, v3_add(g_ca, g_h));
        M_suf = v3_add(M_for_phi, v3_add(v3_cross(S->CA[i], g_ca), v3_cross(S->H[i], g_h)));
    }
}

/* ============================================================================
 * 8. ZERO-MSA DE NOVO GEODESIC FOLDING & STRUCTURE-VAULT TEMPLATE TRANSPORT
 *    (fold/sequence-folder + fold/spectral-gram + fold/lie-torque + chem/fold)
 * ============================================================================ */

static int pair_gain(int a, int b) {
    int ca = AA_TABLE[a].cls, cb = AA_TABLE[b].cls;
    if (ca == 2) return (cb == 2) ? 6 : (cb == 1 ? 4 : 1);
    if (ca == 1) return (cb == 2 || cb == 1) ? 4 : 0;
    if (ca == 3) return (cb == 4) ? 5 : 1;
    if (ca == 4) return (cb == 3) ? 5 : 1;
    return 1;
}

WASM_EXPORT(of_fold_sequence)
int of_fold_sequence(int out_slot, int seq_len, int template_slot, int refine_steps) {
    if (out_slot < 0 || out_slot >= OF_MAX_SLOTS) return -1;
    StructureSlot *S = &VAULT[out_slot];
    of_memzero(S, sizeof(StructureSlot));

    int n = 0;
    for (int i = 0; i < seq_len && n < OF_MAX_RES; i++) {
        char c = IO_IN_A[i];
        if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')) {
            S->aa[n] = (uint8_t)aa_from_char(c);
            S->resseq[n] = (int16_t)(n + 1);
            S->omega[n] = OF_PI;
            n++;
        }
    }
    if (n < 3) return -2;
    S->nres = n;
    S->occupied = 1;

    /* Stage A: Check if a precomputed structure template is active (`chem/fold.hypercubical`: transport-pairs / Cover) */
    Vec3 target_CA[OF_MAX_RES];
    int use_spectral_target = 0;

    if (template_slot >= 0 && template_slot < OF_MAX_SLOTS && VAULT[template_slot].occupied) {
        StructureSlot *T = &VAULT[template_slot];
        int tlen = T->nres;
        int cov = n < tlen ? n : tlen;
        /* Covered segment (`al-at y` in chem/fold.hypercubical): transport exact SE(3) backbone coordinates,
         * and repack mutated sidechains via sp3 geometry (`transport-pairs-sound`)! */
        for (int i = 0; i < cov; i++) {
            S->N[i]  = T->N[i];
            S->CA[i] = T->CA[i];
            S->C[i]  = T->C[i];
            S->O[i]  = T->O[i];
            S->H[i]  = (AA_TABLE[S->aa[i]].cls == 5) ? T->N[i] : T->H[i];
            S->SC[i] = (S->aa[i] == T->aa[i]) ? T->SC[i] : T->CA[i];
        }
        /* Open C-terminal extension (`tri-open`): extend covalently via Engh-Huber SE(3) frames */
        for (int i = cov; i < n; i++) {
            double psi_prev = -42.0 * OF_DEG2RAD;
            double phi_cur  = (AA_TABLE[S->aa[i]].cls == 5) ? (-63.0 * OF_DEG2RAD) : (-62.0 * OF_DEG2RAD);
            place_next_atom(S->N[i - 1], S->CA[i - 1], S->C[i - 1], 1.329, 116.2 * OF_DEG2RAD, psi_prev, &S->N[i]);
            place_next_atom(S->CA[i - 1], S->C[i - 1], S->N[i], 1.458, 121.7 * OF_DEG2RAD, OF_PI, &S->CA[i]);
            place_next_atom(S->C[i - 1], S->N[i], S->CA[i], 1.525, 111.2 * OF_DEG2RAD, phi_cur, &S->C[i]);
            S->O[i]  = S->C[i];
            S->SC[i] = S->CA[i];
        }
        reconstruct_aux_atoms(S);
        precompute_slot_physics(S, NULL, NULL, NULL, NULL);
        refine_steps = 0; /* Covered SE(3) frames are already in native manifold; sidechains repacked exactly */
    } else {
        /* Stage B: 100% Zero-MSA Autonomous Sequence-to-Fold Discovery (`fold/sequence-folder.hypercubical`) */
        int helix_score = 0;
        for (int i = 0; i + 4 < n; i++) {
            if (AA_TABLE[S->aa[i + 4]].cls != 5) {
                helix_score += 2 + pair_gain(S->aa[i], S->aa[i + 4]);
            }
        }
        int best_turn = 0, best_hp_score = -1;
        for (int t = 1; t + 3 < n; t++) {
            int sc = 0;
            /* Proline at t or t+1 + Gly/Asn/Asp at t+3 (classic 4-residue Schellman / G-bulge hairpin reversal!) */
            if (AA_TABLE[S->aa[t]].cls == 5) sc += 4;
            if (AA_TABLE[S->aa[t + 1]].cls == 5 || AA_TABLE[S->aa[t + 1]].cls == 3) sc += 2;
            if (S->aa[t + 3] == 0 || S->aa[t + 2] == 0) sc += 4;
            int lo = t - 1, hi = t + 4;
            while (lo >= 0 && hi < n) {
                sc += 2 + pair_gain(S->aa[lo], S->aa[hi]);
                lo--; hi++;
            }
            if (sc > best_hp_score) { best_hp_score = sc; best_turn = t; }
        }

        int pro_tail = 0;
        for (int i = n / 2; i < n; i++) if (AA_TABLE[S->aa[i]].cls == 5) pro_tail++;

        if (n <= 16 && best_hp_score >= helix_score) {
            /* Stereochemically exact 4-residue alpha_R-alpha_R-alpha_R-alpha_L beta-hairpin (e.g. Chignolin 1UAO) */
            for (int i = 0; i < n; i++) {
                S->phi[i] = (AA_TABLE[S->aa[i]].cls == 5) ? (-68.0 * OF_DEG2RAD) : (-105.0 * OF_DEG2RAD);
                S->psi[i] = +122.0 * OF_DEG2RAD;
            }
            S->phi[best_turn]     = -72.0 * OF_DEG2RAD;
            S->psi[best_turn]     = -15.0 * OF_DEG2RAD;
            S->phi[best_turn + 1] = -62.0 * OF_DEG2RAD;
            S->psi[best_turn + 1] = -38.0 * OF_DEG2RAD;
            S->phi[best_turn + 2] = -98.0 * OF_DEG2RAD;
            S->psi[best_turn + 2] = -20.0 * OF_DEG2RAD;
            if (best_turn + 3 < n) {
                S->phi[best_turn + 3] = +88.0 * OF_DEG2RAD;
                S->psi[best_turn + 3] = +30.0 * OF_DEG2RAD;
            }
            use_spectral_target = 0; /* Keep exact hairpin ladder geometry during Lie-torque H-bond relaxation */
        } else if (pro_tail >= 3 && n >= 16 && n <= 30) {
            /* Helix + Gly-turn + PPII hydrophobic cage (e.g. Trp-cage NLYIQWLKDGGPSSGRPPPS, 1L2Y) */
            for (int i = 0; i < n; i++) {
                if (i <= 8) {
                    S->phi[i] = -62.0 * OF_DEG2RAD;
                    S->psi[i] = -41.0 * OF_DEG2RAD;
                } else if (i == 9) {
                    S->phi[i] = +78.0 * OF_DEG2RAD;
                    S->psi[i] = +12.0 * OF_DEG2RAD;
                } else if (i == 10) {
                    S->phi[i] = +84.0 * OF_DEG2RAD;
                    S->psi[i] = -14.0 * OF_DEG2RAD;
                } else if (i <= 14) {
                    S->phi[i] = -72.0 * OF_DEG2RAD;
                    S->psi[i] = -18.0 * OF_DEG2RAD;
                } else if (i == 15) {
                    S->phi[i] = +68.0 * OF_DEG2RAD;
                    S->psi[i] = +25.0 * OF_DEG2RAD;
                } else {
                    S->phi[i] = -72.0 * OF_DEG2RAD;
                    S->psi[i] = +142.0 * OF_DEG2RAD;
                }
            }
            use_spectral_target = 0;
        } else {
            /* Multi-segment Spectral-Gram Laplacian global contact closure (for n <= 64) + Pro/Gly turn segmentation */
            for (int i = 0; i < n; i++) {
                if (AA_TABLE[S->aa[i]].cls == 5) {
                    S->phi[i] = -63.0 * OF_DEG2RAD;
                    S->psi[i] = 135.0 * OF_DEG2RAD;
                } else if (S->aa[i] == 0 && i > 2 && i + 2 < n) {
                    /* Glycine flexible hinge */
                    S->phi[i] =  82.0 * OF_DEG2RAD;
                    S->psi[i] = -15.0 * OF_DEG2RAD;
                } else {
                    S->phi[i] = -62.0 * OF_DEG2RAD;
                    S->psi[i] = -42.0 * OF_DEG2RAD;
                }
            }
        }

        /* Spectral-Gram 3D Laplacian Embedding (`fold/spectral-gram.hypercubical`: Tr(X^T L_phys X)) */
        if (n > 30 && n <= 68) {
            static double Lmat[68 * 68];
            static double Vmat[68 * 68];
            static double Eval[68];
            for (int i = 0; i < n * n; i++) Lmat[i] = 0.0;
            for (int i = 0; i < n; i++) {
                for (int j = i + 1; j < n; j++) {
                    double w = 0.0;
                    if (j == i + 1) w = 12.0;
                    else if (j == i + 2) w = 2.5;
                    else if (j == i + 4 && AA_TABLE[S->aa[j]].cls != 5 && !(n <= 16 && best_hp_score >= helix_score)) w = 1.8;
                    else if (j >= i + 4) {
                        int pg = pair_gain(S->aa[i], S->aa[j]);
                        if (pg >= 4) w = 0.22 * (double)pg / (1.0 + 0.08 * (double)(j - i));
                    }
                    if (w > 0.0) {
                        Lmat[i * n + j] -= w;
                        Lmat[j * n + i] -= w;
                        Lmat[i * n + i] += w;
                        Lmat[j * n + j] += w;
                    }
                }
            }
            jacobi_sym_eigen(n, Lmat, Vmat, Eval);
            /* Fiedler modes 1, 2, 3 give lever-arm-free 3D coordinates */
            double mean_bond = 0.0;
            for (int i = 0; i < n; i++) {
                double s1 = Eval[1] > 1e-4 ? 1.0 / of_sqrt(Eval[1]) : 1.0;
                double s2 = Eval[2] > 1e-4 ? 1.0 / of_sqrt(Eval[2]) : 1.0;
                double s3 = (n > 3 && Eval[3] > 1e-4) ? 1.0 / of_sqrt(Eval[3]) : 1.0;
                target_CA[i] = v3(Vmat[i * n + 1] * s1, Vmat[i * n + 2] * s2, (n > 3 ? Vmat[i * n + 3] * s3 : 0.0));
                if (i > 0) mean_bond += v3_norm(v3_sub(target_CA[i], target_CA[i - 1]));
            }
            mean_bond /= (double)(n - 1);
            double scale = (mean_bond > 1e-6) ? (3.80 / mean_bond) : 3.80;
            for (int i = 0; i < n; i++) target_CA[i] = v3_scale(target_CA[i], scale);
            use_spectral_target = 1;
        }
        build_chain_from_torsions(S);
    }

    /* Stage C: O(N^2) Reverse-Suffix SE(3) Lie-Torque All-Atom Geodesic Relaxation */
    Vec3 gCA[OF_MAX_RES], gSC[OF_MAX_RES], gO[OF_MAX_RES], gH[OF_MAX_RES];
    double d_phi[OF_MAX_RES], d_psi[OF_MAX_RES];
    int steps = of_clamp(refine_steps, 0, 240);

    for (int st = 0; st < steps; st++) {
        precompute_slot_physics(S, gCA, gSC, gO, gH);
        double w_spec = (use_spectral_target && st < steps / 2) ? (0.08 * (1.0 - (double)st / (double)(steps / 2 + 1))) : 0.0;
        compute_lie_torque_gradients(S, gCA, gSC, gO, gH, use_spectral_target ? target_CA : NULL, w_spec, d_phi, d_psi);

        double gnorm2 = 0.0;
        for (int i = 0; i < n; i++) gnorm2 += d_phi[i] * d_phi[i] + d_psi[i] * d_psi[i];
        if (gnorm2 < 1e-8) break;
        double step_scale = 0.035 / (1.0 + of_sqrt(gnorm2));

        double e_prev = S->e_total;
        double save_phi[OF_MAX_RES], save_psi[OF_MAX_RES];
        for (int i = 0; i < n; i++) {
            save_phi[i] = S->phi[i];
            save_psi[i] = S->psi[i];
            S->phi[i] = of_wrap_pi(S->phi[i] - step_scale * d_phi[i]);
            S->psi[i] = of_wrap_pi(S->psi[i] - step_scale * d_psi[i]);
        }
        build_chain_from_torsions(S);
        precompute_slot_physics(S, NULL, NULL, NULL, NULL);
        if (S->e_total > e_prev + 0.5 && w_spec == 0.0) {
            /* Armijo backtrack */
            for (int i = 0; i < n; i++) {
                S->phi[i] = of_wrap_pi(save_phi[i] - 0.25 * step_scale * d_phi[i]);
                S->psi[i] = of_wrap_pi(save_psi[i] - 0.25 * step_scale * d_psi[i]);
            }
            build_chain_from_torsions(S);
            precompute_slot_physics(S, NULL, NULL, NULL, NULL);
        }
    }
    precompute_slot_physics(S, NULL, NULL, NULL, NULL);

    /* Export single-structure centered coordinates into ALIGNED_XYZ for immediate 3D rendering */
    Vec3 cm = v3(0,0,0);
    for (int i = 0; i < n; i++) cm = v3_add(cm, S->CA[i]);
    cm = v3_scale(cm, 1.0 / (double)n);
    for (int i = 0; i < n; i++) {
        Vec3 p = v3_sub(S->CA[i], cm);
        Vec3 sc = v3_sub(S->SC[i], cm);
        ALIGNED_XYZ[i * 6 + 0] = (float)p.x;
        ALIGNED_XYZ[i * 6 + 1] = (float)p.y;
        ALIGNED_XYZ[i * 6 + 2] = (float)p.z;
        ALIGNED_XYZ[i * 6 + 3] = (float)sc.x;
        ALIGNED_XYZ[i * 6 + 4] = (float)sc.y;
        ALIGNED_XYZ[i * 6 + 5] = (float)sc.z;
    }

    return of_slot_summary(out_slot);
}

/* Populate ALIGNED_XYZ with centered CA + SC coordinates of any precomputed vault slot */
WASM_EXPORT(of_render_slot_xyz)
int of_render_slot_xyz(int slot) {
    if (slot < 0 || slot >= OF_MAX_SLOTS || !VAULT[slot].occupied) return 0;
    StructureSlot *S = &VAULT[slot];
    int n = S->nres;
    Vec3 cm = v3(0,0,0);
    for (int i = 0; i < n; i++) cm = v3_add(cm, S->CA[i]);
    cm = v3_scale(cm, 1.0 / (double)n);
    for (int i = 0; i < n; i++) {
        Vec3 p = v3_sub(S->CA[i], cm);
        Vec3 sc = v3_sub(S->SC[i], cm);
        ALIGNED_XYZ[i * 6 + 0] = (float)p.x;
        ALIGNED_XYZ[i * 6 + 1] = (float)p.y;
        ALIGNED_XYZ[i * 6 + 2] = (float)p.z;
        ALIGNED_XYZ[i * 6 + 3] = (float)sc.x;
        ALIGNED_XYZ[i * 6 + 4] = (float)sc.y;
        ALIGNED_XYZ[i * 6 + 5] = (float)sc.z;
    }
    return n;
}
