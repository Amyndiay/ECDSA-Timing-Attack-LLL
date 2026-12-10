# =====================================================================
# PIPELINE TPM-FAIL : ATTAQUE TEMPORELLE (LLL, avec comparaison BKZ)
# VERSION FINALE CORRIGÉE
# =====================================================================
# Règles de réalisme :
#   (1) La SÉLECTION repose uniquement sur un proxy observable (la durée).
#   (2) La lattice n'utilise JAMAIS le ground truth : f est une HYPOTHÈSE.
#   (3) La décision finale est la clé publique : Q' = cand·G == Q.
#       alpha_reelle ne sert qu'à dériver Q une fois et à l'ORACLE d'analyse
#       (fuite_bits, surcoût de norme), jamais dans la sélection, la lattice
#       ou la décision.
#
# Corrections par rapport à la version précédente :
#   - figures : polices plus grandes, plus de titres internes ;
#   - fig. de convergence : on compare la cible au plus court vecteur NON
#     TRIVIAL (le vecteur (0,...,0,n,0) est toujours en première ligne) ;
#   - réduction avec option BKZ (comparaison LLL / BKZ-20 / BKZ-30) ;
#   - surcoût de norme du vecteur cible MESURÉ sur les données réelles ;
#   - probabilité hypergéométrique (tirage sans remise) au lieu de p^m.
#
# Sur Colab, installer d'abord fpylll :
#   !sudo apt-get update -qq && sudo apt-get install -y -qq libgmp-dev libmpfr-dev
#   !pip install fpylll
# =====================================================================


import os, sys, math, random, time, warnings
from math import comb
import numpy as np
import pandas as pd


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
try:
    get_ipython().run_line_magic("matplotlib", "inline")
except Exception:
    pass


warnings.filterwarnings("ignore")
plt.rcParams.update({
    "font.size": 13, "axes.titlesize": 13, "axes.labelsize": 12,
    "legend.fontsize": 10, "figure.dpi": 120, "savefig.dpi": 200,
    "savefig.bbox": "tight", "axes.grid": True, "grid.alpha": 0.3,
    "grid.linestyle": ":",
})


try:
    from fpylll import IntegerMatrix, LLL, BKZ
    print("✅ fpylll importé (LLL, BKZ)")
except ImportError:
    raise ImportError("fpylll requis (voir les commandes d'installation en en-tête).")


# ---------------------------------------------------------------------
# CONFIGURATION
# ---------------------------------------------------------------------
PATH_RAWDATA = os.environ.get("RAWDATA", "")
if not PATH_RAWDATA:
    raise RuntimeError("Définissez la variable d'environnement RAWDATA vers rawdata.csv.")


# P-256 (NIST secp256r1)
modulo_q = 115792089210356248762697446949407573529996955224135760342422259061068512044369
# Digest associé aux signatures étudiées (à confirmer avec le protocole/dataset).
# Peut être surchargé par DIGEST_H (hexadécimal, sans préfixe 0x).
digest_h = int(os.environ.get(
    "DIGEST_H",
    "b39eaeb437e33087132f01c2abc60c6a16904ee3771cd7b0d622d01061b40729"
), 16)
# La clé publique Q est une donnée publique à fournir séparément.
# Ne jamais remplacer ces variables par une clé privée ou en déduire Q dans ce dépôt.
QX_ENV = os.environ.get("ECDSA_QX", "")
QY_ENV = os.environ.get("ECDSA_QY", "")
THRESHOLD_8BIT = 4.06e8                      # cycles : seuil OBSERVABLE (TPM-FAIL)


# Choix d'exécution (mettre False pour alléger)
ORACLE_ANALYSE = False     # désactivé dans la version publique (aucun secret/oracle)
RUN_SYNTH      = True      # validation sur instances synthétiques (LLL)
RUN_BKZ        = True      # comparaison LLL / BKZ-20 / BKZ-30 (synthétique)
RUN_REEL       = True      # expérience sur rawdata.csv (f = 8)
RUN_F6_REEL    = True      # idem pour f = 6
RUN_PONDEREE   = True      # lattice pondérée (proxy durée)
PREFILTRE      = True      # accélération : écarte les candidats incompatibles
                           # avec >= 50 % des contraintes (la décision reste Q'==Q)


GRILLES_SYN = {8: range(26, 41), 6: range(40, 66)}
R_SYN       = {8: 30, 6: 40}                 # essais par point (synthétique)
R_REEL      = 30                             # essais par point (réel)
DIMS_REEL_8 = range(26, 45)
DIMS_REEL_6 = range(36, 71, 2)
DIMS_REEL_P = range(26, 51, 2)
# (f, grille de m, essais R, tailles de bloc : None = LLL seul)
BKZ_PLAN = [(8, range(24, 38), 30, (None, 20, 30)),
            (6, range(38, 60, 2), 20, (None, 30))]


if os.environ.get("QUICK") == "1":           # test rapide de bon fonctionnement
    GRILLES_SYN = {8: range(32, 36), 6: range(46, 49)}
    R_SYN = {8: 4, 6: 3}
    R_REEL = 3
    DIMS_REEL_8 = range(35, 38); DIMS_REEL_6 = range(56, 60, 2); DIMS_REEL_P = range(42, 46, 2)
    BKZ_PLAN = [(8, range(33, 36), 4, (None, 20)), (6, range(46, 49, 2), 3, (None, 30))]


# ---------------------------------------------------------------------
# ARITHMÉTIQUE P-256 (validation par clé publique)
# ---------------------------------------------------------------------
P256_P  = 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff
P256_A  = (P256_P - 3) % P256_P
P256_GX = 0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296
P256_GY = 0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5
P256_N  = modulo_q


def _fp_inv(x, p=P256_P):
    return pow(x % p, p - 2, p)


def _jac_double(X, Y, Z, a, p):
    if Z == 0 or Y == 0:
        return 0, 1, 0
    XX = (X * X) % p; YY = (Y * Y) % p; YYYY = (YY * YY) % p; ZZ = (Z * Z) % p
    S = (2 * ((X + YY) * (X + YY) % p - XX - YYYY)) % p
    M = (3 * XX + a * (ZZ * ZZ % p)) % p
    X3 = (M * M - 2 * S) % p
    Y3 = (M * (S - X3) - 8 * YYYY) % p
    Z3 = (2 * Y * Z) % p
    return X3, Y3, Z3


def ec_mul(k, P=(P256_GX, P256_GY)):
    """k*P en coordonnées jacobiennes (une seule inversion à la fin)."""
    k %= P256_N
    if k == 0 or P is None:
        return None
    p, a = P256_P, P256_A
    RX, RY, RZ = 0, 1, 0
    BX, BY, BZ = P[0] % p, P[1] % p, 1
    while k:
        if k & 1:
            if RZ == 0:
                RX, RY, RZ = BX, BY, BZ
            elif BZ != 0:
                Z1Z1 = (RZ * RZ) % p; Z2Z2 = (BZ * BZ) % p
                U1 = (RX * Z2Z2) % p; U2 = (BX * Z1Z1) % p
                S1 = (RY * BZ % p) * Z2Z2 % p; S2 = (BY * RZ % p) * Z1Z1 % p
                if U1 == U2:
                    if S1 != S2:
                        RX, RY, RZ = 0, 1, 0
                    else:
                        RX, RY, RZ = _jac_double(RX, RY, RZ, a, p)
                else:
                    H = (U2 - U1) % p; r = (S2 - S1) % p
                    HH = (H * H) % p; HHH = (H * HH) % p; V = (U1 * HH) % p
                    X3 = (r * r - HHH - 2 * V) % p
                    Y3 = (r * (V - X3) - S1 * HHH) % p
                    Z3 = (RZ * BZ % p) * H % p
                    RX, RY, RZ = X3, Y3, Z3
        BX, BY, BZ = _jac_double(BX, BY, BZ, a, p)
        k >>= 1
    if RZ == 0:
        return None
    Zinv = _fp_inv(RZ, p); Zinv2 = (Zinv * Zinv) % p
    return ((RX * Zinv2) % p, (RY * Zinv2 % p) * Zinv % p)


if not QX_ENV or not QY_ENV:
    raise RuntimeError(
        "Clé publique manquante : définissez ECDSA_QX et ECDSA_QY "
        "(coordonnées hexadécimales du point public Q)."
    )
CLE_PUBLIQUE_Q = (int(QX_ENV, 16), int(QY_ENV, 16))
if not (0 <= CLE_PUBLIQUE_Q[0] < P256_P and 0 <= CLE_PUBLIQUE_Q[1] < P256_P):
    raise ValueError("Coordonnées Q hors du corps P-256.")
if (CLE_PUBLIQUE_Q[1] ** 2 - (CLE_PUBLIQUE_Q[0] ** 3 + P256_A * CLE_PUBLIQUE_Q[0])) % P256_P != 0:
    raise ValueError("Le point Q fourni n'appartient pas à la courbe P-256.")
print("Clé publique Q chargée depuis la configuration.")


def verifier_cle_publique(cand):
    """Règle 3 : Q' = cand·G == Q ? (résultats mémoïsés)."""
    if cand is None or cand <= 0 or cand >= P256_N:
        return False
    cache = verifier_cle_publique._cache
    hit = cache.get(cand)
    if hit is not None:
        return hit
    res = ec_mul(cand) == CLE_PUBLIQUE_Q
    if len(cache) < 500000:
        cache[cand] = res
    return res
verifier_cle_publique._cache = {}


def verifier_signature_ecdsa(cand, r_val, s_val, e_hash):
    """Contrôle complémentaire : la clé candidate reproduit-elle r ?"""
    try:
        if not (0 < r_val < P256_N and 0 < s_val < P256_N):
            return False
        k = (_fp_inv(s_val, P256_N) * (e_hash + cand * r_val)) % P256_N
        R = ec_mul(k)
        return R is not None and (R[0] % P256_N) == (r_val % P256_N)
    except Exception:
        return False


# =====================================================================
# PARTIE 1 : CHARGEMENT DE RAWDATA.CSV
# =====================================================================
print("\n" + "=" * 80 + "\nPARTIE 1 : CHARGEMENT DE RAWDATA.CSV\n" + "=" * 80)
if not os.path.exists(PATH_RAWDATA):
    raise FileNotFoundError(f"Fichier introuvable : {PATH_RAWDATA} (Drive monté ?)")


df_raw = pd.read_csv(PATH_RAWDATA, header=None)
df_raw.columns = [f"col_{i}" for i in range(df_raw.shape[1])]
print(f"📊 CSV brut : {df_raw.shape}")


def hex_to_int(val):
    try:
        return int(str(val).strip(), 16)
    except (ValueError, TypeError):
        return 0


df_raw["duration"] = pd.to_numeric(df_raw["col_5"], errors="coerce")
df_raw["r_int"] = df_raw["col_1"].astype(str).apply(hex_to_int)
df_raw["s_int"] = df_raw["col_2"].astype(str).apply(hex_to_int)
df_raw = df_raw.dropna(subset=["duration"])
df_raw = df_raw[(df_raw["duration"] > 0) & (df_raw["r_int"] > 0) & (df_raw["s_int"] > 0)]
df_raw = df_raw.reset_index(drop=True)
print(f"📈 Signatures brutes : {len(df_raw)} | durée min/médiane/max : "
      f"{df_raw['duration'].min():.0f} / {df_raw['duration'].median():.0f} / {df_raw['duration'].max():.0f}")


# --- ORACLE d'analyse (clé privée) : JAMAIS dans la sélection/lattice/décision ---
if ORACLE_ANALYSE:
    print("🔍 [ORACLE] fuite_bits (analyse a posteriori uniquement)...")
    def _fuite_bits(r_val, s_val):
        k = ((digest_h + alpha_reelle * r_val) * pow(s_val, -1, modulo_q)) % modulo_q
        return max(0, 256 - k.bit_length())
    df_raw["fuite_bits"] = [_fuite_bits(int(r), int(s)) for r, s in zip(df_raw["r_int"], df_raw["s_int"])]
    base = max(1, (df_raw["fuite_bits"] == 0).sum())
    for b in range(0, 16):
        c = int((df_raw["fuite_bits"] == b).sum())
        if c:
            print(f"   {b:2d} bits → {c:5d} signatures  {'█' * int(c / base * 30)}")
else:
    df_raw["fuite_bits"] = np.nan


# --- Figure 1 (le titre est dans la légende LaTeX) ---
ncols = 3 if ORACLE_ANALYSE else 1
fig, axes = plt.subplots(1, ncols, figsize=(5.5 * ncols, 4.5), squeeze=False)
axes = axes[0]
axes[0].hist(df_raw["duration"], bins=120, color="royalblue", edgecolor="none", alpha=0.85)
axes[0].axvline(THRESHOLD_8BIT, color="crimson", linewidth=2.5, label=f"Seuil\n({THRESHOLD_8BIT:.2e} c)")
axes[0].set_title("Temps d'exécution", fontweight="bold")
axes[0].set_xlabel("Cycles"); axes[0].set_ylabel("Fréquence"); axes[0].legend()
if ORACLE_ANALYSE:
    fc = df_raw["fuite_bits"].value_counts().sort_index()
    axes[1].bar(fc.index, fc.values, color=["#2ecc71" if b >= 8 else "#f39c12" if b >= 4 else "#95a5a6" for b in fc.index],
                edgecolor="black", linewidth=0.5)
    axes[1].set_yscale("log"); axes[1].set_title("[ORACLE] Biais des nonces", fontweight="bold")
    axes[1].set_xlabel("Bits à zéro en tête"); axes[1].set_ylabel("Nombre de signatures")
    sp = df_raw.sample(min(5000, len(df_raw)), random_state=42)
    sc = axes[2].scatter(sp["duration"], sp["fuite_bits"], c=sp["fuite_bits"], cmap="RdYlGn", s=8, alpha=0.6)
    axes[2].axvline(THRESHOLD_8BIT, color="crimson", linewidth=1.5)
    axes[2].set_title("[ORACLE] Durée ↔ fuite", fontweight="bold")
    axes[2].set_xlabel("Cycles"); axes[2].set_ylabel("Bits de fuite"); plt.colorbar(sc, ax=axes[2])
plt.tight_layout(); plt.savefig("Fig_1_Analyse_Rawdata.png"); plt.show()


# =====================================================================
# PARTIE 2 : FILTRAGE TEMPOREL (100 % OBSERVABLE)
# =====================================================================
print("\n" + "=" * 80 + "\nPARTIE 2 : FILTRAGE TEMPOREL\n" + "=" * 80)
median_time = df_raw["duration"].median()
mad = np.median(np.abs(df_raw["duration"] - median_time))
seuil_mad = median_time + 3 * mad                       # MAD unilatérale : on garde les rapides
df_clean = df_raw[df_raw["duration"] < seuil_mad].copy()
print(f"🔬 médiane={median_time:.0f} | MAD={mad:.0f} | seuil MAD={seuil_mad:.0f} | "
      f"seuil TPM-FAIL={THRESHOLD_8BIT:.2e} | retirées (aberrantes) : {len(df_raw) - len(df_clean)}")
if seuil_mad < THRESHOLD_8BIT:
    print("⚠️ seuil MAD < seuil TPM-FAIL : vérifier le nettoyage")


df_temporel = df_clean[df_clean["duration"] < THRESHOLD_8BIT]
indices_temporel = df_temporel.index.tolist()
pool_temporel = indices_temporel
print(f"📊 Signatures retenues (durée < seuil) : {len(pool_temporel)}")


# Accès rapides (évite df.loc dans les boucles d'attaque)
R_OF = df_clean["r_int"].to_dict()
S_OF = df_clean["s_int"].to_dict()
DUR_OF = df_clean["duration"].to_dict()
FUITE_OF = df_clean["fuite_bits"].to_dict() if ORACLE_ANALYSE else {}
top300 = df_clean.nsmallest(300, "duration").index.tolist()    # m plus rapides (observable)


if ORACLE_ANALYSE and pool_temporel:
    nb_ok, npool = int((df_temporel["fuite_bits"] >= 8).sum()), len(df_temporel)
    print(f"📊 [ORACLE] pureté p(fuite ≥ 8 bits) = {nb_ok / npool:.3f} | "
          f"fuite moyenne = {df_temporel['fuite_bits'].mean():.2f}")
    print("   P(sous-ensemble 100 % conforme), tirage sans remise : "
          + ", ".join(f"m={m}: {comb(nb_ok, m) / comb(npool, m):.3f}" for m in (30, 34, 38, 42)))
    print("   Répartition [ORACLE] de la fuite dans le pool : "
          + ", ".join(f"{b}b:{int((df_temporel['fuite_bits'] == b).sum())}" for b in range(0, 14)))


print(f"\n📊 Seuils par quantile (observable) :\n   {'Bits':>4} | {'Seuil':>14} | {'N':>6} | {'[oracle] fuite moy':>18}")
for b in [2, 4, 6, 8, 10, 12]:
    n_cible = max(int(len(df_clean) / 2 ** b), 10)
    seuil_q = df_clean["duration"].quantile(n_cible / len(df_clean))
    sel = df_clean[df_clean["duration"] <= seuil_q]
    fm = sel["fuite_bits"].mean() if ORACLE_ANALYSE else float("nan")
    print(f"   {b:>4} | {seuil_q:>14.0f} | {len(sel):>6} | {fm:>18.2f}")


fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
axes[0].hist(df_raw["duration"], bins=150, color="#3498db", edgecolor="none", alpha=0.8)
axes[0].axvline(seuil_mad, color="crimson", linestyle="--", linewidth=2, label=f"Seuil MAD ({seuil_mad:.2e})")
axes[0].axvline(THRESHOLD_8BIT, color="orange", linewidth=2.5, label=f"Seuil TPM-FAIL ({THRESHOLD_8BIT:.2e})")
axes[0].set_title("Distribution des temps et seuils", fontweight="bold")
axes[0].set_xlabel("Cycles"); axes[0].set_ylabel("Fréquence"); axes[0].legend()
zoom = df_clean["duration"] < THRESHOLD_8BIT * 1.5
axes[1].hist(df_clean.loc[zoom, "duration"], bins=80, color="#1abc9c", edgecolor="none", alpha=0.8)
axes[1].axvline(THRESHOLD_8BIT, color="orange", linewidth=2.5, label="Seuil")
axes[1].set_title("Zone rapide : signatures candidates", fontweight="bold")
axes[1].set_xlabel("Cycles"); axes[1].legend()
plt.tight_layout(); plt.savefig("Fig_2_Filtrage_Temporel.png"); plt.show()


# =====================================================================
# PARTIE 3 : LATTICE HNP (§5.5) + RÉDUCTION (LLL / BKZ) + EXTRACTION
# =====================================================================
def params_f(f_bits):
    max_k = 2 ** (256 - f_bits)
    half_max = (max_k + 1) // 2
    w = -(-modulo_q // half_max)                         # ceil(n / half_max)
    return max_k, half_max, w


def assumed_f_bits(confidence, f_lo=6, f_hi=8):
    """HYPOTHÈSE de f par signature, dérivée du RANG d'un proxy observable."""
    c = np.asarray(confidence, dtype=float)
    if len(c) == 0:
        return []
    ranks = np.empty(len(c), dtype=int); ranks[c.argsort()] = np.arange(len(c))
    return np.round(f_lo + ranks / max(len(c) - 1, 1) * (f_hi - f_lo)).astype(int).tolist()


def lattice_ponderee_depuis_rs(r_vals, s_vals, f_list, e=digest_h):
    """Base (m+2)x(m+2) : lignes w_i·n | (w_i·alpha_i, 1, 0) | (−w_i·u_i, 0, n).
    Vecteur cible : (w_1·δ_1, …, w_m·δ_m, d, n)."""
    m = len(r_vals)
    A = IntegerMatrix(m + 2, m + 2)
    alphas, betas, maxks = [], [], []
    for i, (r, s, fb) in enumerate(zip(r_vals, s_vals, f_list)):
        s_inv = pow(s, -1, modulo_q)
        max_k, half_max, w = params_f(fb)
        al = s_inv * r % modulo_q
        be = s_inv * e % modulo_q
        A[i, i] = w * modulo_q
        A[m, i] = w * al
        A[m + 1, i] = w * ((be - half_max) % modulo_q)
        alphas.append(al); betas.append(be); maxks.append(max_k)
    A[m, m] = 1
    A[m + 1, m + 1] = modulo_q
    return A, (alphas, betas, maxks)


def lattice_depuis_rs(r_vals, s_vals, f_bits, e=digest_h):
    """Lattice uniforme = lattice pondérée avec f constant (même construction)."""
    return lattice_ponderee_depuis_rs(r_vals, s_vals, [f_bits] * len(r_vals), e)


def reduire(A, beta=None):
    """LLL (delta = 0,99), puis BKZ de taille de bloc beta si demandé."""
    LLL.reduction(A)
    if beta:
        BKZ.reduction(A, BKZ.Param(block_size=beta))


def min_nontrivial(A, m):
    """log2 de la norme du plus court vecteur NON TRIVIAL de la base réduite.
    Le vecteur trivial (0,...,0,±n,0) est exclu : il est toujours en tête."""
    best = None
    for i in range(A.nrows):
        row = [int(A[i, j]) for j in range(m + 2)]
        if all(x == 0 for j, x in enumerate(row) if j != m):
            continue
        l = 0.5 * math.log2(sum(x * x for x in row))
        best = l if best is None else min(best, l)
    return best


def extraire_cle(A, meta, m):
    """Teste ±(coordonnée d) de chaque ligne réduite ; décision = clé publique.
    Le pré-filtre (accélération) écarte les candidats donnant k_i < 2^(256-f)
    pour moins de 50 % des signatures ; il n'intervient pas dans la décision."""
    alphas, betas, maxks = meta
    vus = set()
    for i in range(A.nrows):
        v = int(A[i, m])
        for d in (v % modulo_q, (-v) % modulo_q):
            if d == 0 or d in vus:
                continue
            vus.add(d)
            if PREFILTRE:
                bons = sum(((a * d + b) % modulo_q) < mk for a, b, mk in zip(alphas, betas, maxks))
                if bons < 0.5 * len(alphas):
                    continue
            if verifier_cle_publique(d):
                return d
    return None


def attaque_hnp(indices, f_list, beta=None):
    r_vals = [R_OF[int(i)] for i in indices]
    s_vals = [S_OF[int(i)] for i in indices]
    A, meta = lattice_ponderee_depuis_rs(r_vals, s_vals, f_list)
    reduire(A, beta)
    d = extraire_cle(A, meta, len(r_vals))
    return d is not None, d


def attaque_hnp_lll(indices, f_bits=8, beta=None):
    return attaque_hnp(indices, [f_bits] * len(indices), beta)


def attaque_hnp_ponderee(indices, f_list):
    return attaque_hnp(indices, f_list)


def wilson(k, n, z=1.96):
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def m_theorique(f_bits):
    return (256 + 2.5) / (f_bits - 0.25)                 # formule du §5.9.1


def log2_gh(m, f_bits):
    """log2 de lambda_1 (heuristique gaussienne) pour la base ci-dessus (dim m+2, lambda=n)."""
    _, _, w = params_f(f_bits)
    L = math.log2(modulo_q)
    return 0.5 * math.log2((m + 2) / (2 * math.pi * math.e)) + (m * math.log2(w) + (m + 1) * L) / (m + 2)


def seuils(d):
    """d[m][0] = taux de succès ; renvoie (m50, m95)."""
    ms = sorted(d)
    return (next((m for m in ms if d[m][0] >= 0.5), None),
            next((m for m in ms if d[m][0] >= 0.95), None))


def fmt(x):
    return "--" if x is None else str(x)


# =====================================================================
# PARTIE 4 : VALIDATION SYNTHÉTIQUE (instances HNP exactes, sans sélection)
# =====================================================================
def instance_synthetique(m, f_bits, rng):
    d = rng.randrange(1, modulo_q)
    r_vals, s_vals, ks = [], [], []
    while len(r_vals) < m:
        k = rng.randrange(1, 2 ** (256 - f_bits))        # k < 2^(256-f), uniforme
        r = rng.randrange(1, modulo_q)                   # la base n'utilise que r mod n
        s = pow(k, -1, modulo_q) * (digest_h + d * r) % modulo_q
        if s != 0:
            r_vals.append(r); s_vals.append(s); ks.append(k)
    return d, r_vals, s_vals, ks


def essai_synthetique(m, f_bits, seed, beta=None):
    """Renvoie (succès, log2||v||, log2 du plus court vecteur non trivial)."""
    rng = random.Random(seed)
    d, r_vals, s_vals, ks = instance_synthetique(m, f_bits, rng)
    A, meta = lattice_depuis_rs(r_vals, s_vals, f_bits)
    _, half_max, w = params_f(f_bits)
    reduire(A, beta)
    cands = set()
    for i in range(A.nrows):
        v = int(A[i, m]); cands.add(v % modulo_q); cands.add((-v) % modulo_q)
    ok = d in cands                                      # clé connue : comparaison directe
    cible2 = sum((w * (k - half_max)) ** 2 for k in ks) + d ** 2 + modulo_q ** 2
    return ok, 0.5 * math.log2(cible2), min_nontrivial(A, m)


res_syn = {}
if RUN_SYNTH:
    print("\n" + "=" * 80 + "\nPARTIE 4 : VALIDATION SYNTHÉTIQUE (LLL)\n" + "=" * 80)
    for f, ms in GRILLES_SYN.items():
        res_syn[f] = {}; R = R_SYN[f]; t0 = time.time()
        for m in ms:
            succ, lc, lb = 0, [], []
            for j in range(R):
                ok, a, b = essai_synthetique(m, f, seed=(f * 1000 + m) * 1000 + j)
                succ += ok; lc.append(a); lb.append(b)
            lo, hi = wilson(succ, R)
            pred = math.log2(modulo_q) + 0.5 * math.log2((m + 4) / 3)
            res_syn[f][m] = (succ / R, lo, hi, float(np.mean(lc)), float(np.mean(lb)), log2_gh(m, f))
            print(f"f={f:>2} m={m:>2} | {succ:>2}/{R} ({succ / R * 100:5.1f}%) | "
                  f"log2‖v‖ mesuré {np.mean(lc):.2f} vs prédit {pred:.2f} | "
                  f"marge GH {log2_gh(m, f) - np.mean(lc):+.2f} bit")
        print(f"   ⏱ f={f} : {time.time() - t0:.0f} s")
    print("\nTableau LaTeX (f & m_th & m_50 & m_95) :")
    for f, d in res_syn.items():
        m50, m95 = seuils(d)
        print(f"{f} & {m_theorique(f):.1f} & {fmt(m50)} & {fmt(m95)} \\\\")


    # Fig. synthétique : taux de succès
    fig, axes = plt.subplots(1, len(res_syn), figsize=(6.5 * len(res_syn), 4.8), squeeze=False)
    for ax, (f, d) in zip(axes[0], res_syn.items()):
        ms = sorted(d)
        p = np.array([d[m][0] for m in ms]); lo = np.array([d[m][1] for m in ms]); hi = np.array([d[m][2] for m in ms])
        ax.errorbar(ms, p * 100, yerr=[(p - lo) * 100, (hi - p) * 100], marker="o", capsize=3, color="#2980b9")
        ax.axvline(m_theorique(f), color="crimson", linestyle="--", label=f"prédiction : {m_theorique(f):.1f}")
        ax.set_title(f"Instances synthétiques, f = {f} bits", fontweight="bold")
        ax.set_xlabel("Nombre de signatures m"); ax.set_ylabel(f"Taux de succès (%), R = {R_SYN[f]}")
        ax.set_ylim(-5, 105); ax.legend(loc="lower right")
    plt.tight_layout(); plt.savefig("Fig_Synthetique.png"); plt.show()


    # Fig. convergence : cible vs plus court vecteur NON TRIVIAL, et marge GH
    fig, axes = plt.subplots(1, len(res_syn), figsize=(6.5 * len(res_syn), 4.8), squeeze=False)
    for ax, (f, d) in zip(axes[0], res_syn.items()):
        ms = sorted(d)
        ax.plot(ms, [d[m][4] - d[m][3] for m in ms], "o-", color="#27ae60",
                label="log2‖b non trivial‖ − log2‖v‖")
        ax.plot(ms, [d[m][5] - d[m][3] for m in ms], "s--", color="#8e44ad",
                label="marge GH : log2 λ1(GH) − log2‖v‖")
        ax.axhline(0, color="gray"); ax.axvline(m_theorique(f), color="crimson", linestyle=":", label="prédiction")
        ax.set_title(f"Convergence de LLL, f = {f}", fontweight="bold")
        ax.set_xlabel("Nombre de signatures m"); ax.set_ylabel("bits"); ax.legend(fontsize=9)
    plt.tight_layout(); plt.savefig("Fig_Convergence_LLL.png"); plt.show()


# =====================================================================
# PARTIE 4B : COMPARAISON LLL / BKZ (instances synthétiques)
# =====================================================================
res_bkz = {}
if RUN_BKZ:
    print("\n" + "=" * 80 + "\nPARTIE 4B : COMPARAISON LLL / BKZ (synthétique)\n" + "=" * 80)
    for f, ms, R, betas in BKZ_PLAN:
        for beta in betas:
            t0 = time.time(); taux = {}
            for m in ms:
                succ = sum(essai_synthetique(m, f, (f * 1000 + m) * 1000 + j, beta)[0] for j in range(R))
                taux[m] = (succ / R,)
            res_bkz[(f, beta)] = taux
            m50, m95 = seuils(taux)
            nom = "LLL" if beta is None else f"BKZ-{beta}"
            print(f"f={f} {nom:<7} (R={R}) : m50={fmt(m50)}  m95={fmt(m95)}  ({time.time() - t0:.0f} s)")
    print("\nPrédiction (oracle SVP) : " + ", ".join(f"f={f}: {m_theorique(f):.1f}" for f, *_ in BKZ_PLAN))


# =====================================================================
# PARTIE 5 : EXPÉRIENCE SUR DONNÉES RÉELLES (sous-ensembles aléatoires du pool)
# =====================================================================
def courbe_reelle(f_bits, dims, R=30, ponderee=False, seed=2024):
    rng = np.random.default_rng(seed + f_bits + (100 if ponderee else 0))
    suivi_pur = ORACLE_ANALYSE and (not ponderee) and f_bits == 8
    out = {}
    for dim in dims:
        dim = int(dim)
        if len(pool_temporel) < dim:
            print(f"   (pool de {len(pool_temporel)} signatures < m={dim} : arrêt)"); break
        succ = n_pur = s_pur = 0
        for _ in range(R):
            sel = [int(i) for i in rng.choice(pool_temporel, size=dim, replace=False)]
            if ponderee:
                fb = assumed_f_bits([-DUR_OF[i] for i in sel], 6, 8)
                ok, _c = attaque_hnp_ponderee(sel, fb)
            else:
                ok, _c = attaque_hnp_lll(sel, f_bits)
            succ += ok
            if suivi_pur and all(FUITE_OF[i] >= 8 for i in sel):   # [ORACLE] analyse seule
                n_pur += 1; s_pur += ok
        lo, hi = wilson(succ, R)
        out[dim] = (succ / R, lo, hi)
        extra = f" | [oracle] sous-ensembles 100 % purs : succès {s_pur}/{n_pur}" if suivi_pur else ""
        print(f"   f={f_bits}{' pond.' if ponderee else ''} m={dim:>2} | {succ:>2}/{R} ({succ / R * 100:5.1f}%){extra}")
    return out


def courbe_topm(f_bits, dims):
    """Stratégie déterministe réaliste : les m signatures les plus rapides (0 ou 1 par m)."""
    out = {}
    for m in dims:
        ok, _c = attaque_hnp_lll(top300[:int(m)], f_bits)
        out[int(m)] = (float(ok), float(ok), float(ok))
        print(f"   top-m f={f_bits} m={m:>2} | {'OK' if ok else 'échec'}")
    return out


reel8, reel6, reelP, top8 = {}, {}, {}, {}
if RUN_REEL:
    print("\n" + "=" * 80 + "\nPARTIE 5 : DONNÉES RÉELLES (LLL, validation Q'==Q)\n" + "=" * 80)
    print(f"Pool : {len(pool_temporel)} signatures | essais par point : {R_REEL}")
    t0 = time.time()
    reel8 = courbe_reelle(8, DIMS_REEL_8, R=R_REEL)
    top8 = courbe_topm(8, DIMS_REEL_8)
    if RUN_F6_REEL:
        reel6 = courbe_reelle(6, DIMS_REEL_6, R=R_REEL)
    if RUN_PONDEREE:
        reelP = courbe_reelle(8, DIMS_REEL_P, R=R_REEL, ponderee=True)
    print(f"⏱ Partie 5 : {time.time() - t0:.0f} s")
    print("\nSeuils réels (m_50, m_95) :")
    for nom, d in (("f=8 aléatoire", reel8), ("f=6 aléatoire", reel6), ("pondérée", reelP)):
        if d:
            m50, m95 = seuils(d)
            print(f"   {nom:<14} : m_50={fmt(m50)}  m_95={fmt(m95)}")


# =====================================================================
# FIGURE RÉELLE UNIQUEMENT (TPM-FAIL, sans comparaison synthétique)
# =====================================================================
if RUN_REEL:
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))

    for ax, f, reel in ((axes[0], 8, reel8), (axes[1], 6, reel6)):
        if reel:
            dr = sorted(reel)
            p = np.array([reel[m][0] for m in dr])
            lo = np.array([reel[m][1] for m in dr])
            hi = np.array([reel[m][2] for m in dr])

            ax.errorbar(
                dr, p * 100,
                yerr=[(p - lo) * 100, (hi - p) * 100],
                marker="s", capsize=3,
                color="#2980b9",
                label=f"TPM-FAIL réel (R={R_REEL})"
            )

        if f == 8 and top8:
            ts = sorted(top8)
            ax.plot(
                ts, [top8[m][0] * 100 for m in ts],
                "x", color="#c0392b", markersize=9,
                label="Réel, $m$ plus rapides"
            )

        ax.axvline(
            m_theorique(f), color="crimson", linestyle="--",
            label=f"prédiction : {m_theorique(f):.1f}"
        )

        ax.set_title(f"TPM-FAIL réel, $f = {f}$", fontweight="bold")
        ax.set_xlabel("Nombre de signatures $m$")
        ax.set_ylabel("Taux de succès (%)")
        ax.set_ylim(-5, 105)
        ax.legend(fontsize=9, loc="lower right")

    plt.tight_layout()
    plt.savefig("Fig_Reel_TPMFAIL.png")
    plt.show()


# =====================================================================
# FIGURE COMPARATIVE INDICATIVE (optionnelle, séparée)
# =====================================================================
if RUN_SYNTH or RUN_REEL:
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for ax, f, reel in ((axes[0], 8, reel8), (axes[1], 6, reel6)):
        if res_syn.get(f):
            ms = sorted(res_syn[f])
            ax.plot(ms, [res_syn[f][m][0] * 100 for m in ms], "o-",
                    color="#7f8c8d", label=f"Synthétique (R={R_SYN[f]})")
        if reel:
            dr = sorted(reel)
            p = np.array([reel[m][0] for m in dr])
            lo = np.array([reel[m][1] for m in dr])
            hi = np.array([reel[m][2] for m in dr])
            ax.errorbar(dr, p * 100, yerr=[(p - lo) * 100, (hi - p) * 100],
                        marker="s", capsize=3, color="#2980b9",
                        label=f"TPM-FAIL réel (R={R_REEL})")
        ax.set_title(f"Comparaison indicative, $f = {f}$", fontweight="bold")
        ax.set_xlabel("Nombre de signatures $m$")
        ax.set_ylabel("Taux de succès (%)")
        ax.set_ylim(-5, 105)
        ax.legend(fontsize=9, loc="lower right")
    plt.tight_layout()
    plt.savefig("Fig_Comparaison_Indicative.png")
    plt.show()


# =====================================================================
# PARTIE 5B : SURCOÛT DE NORME DU VECTEUR CIBLE MESURÉ SUR LES DONNÉES RÉELLES
# =====================================================================
if ORACLE_ANALYSE and pool_temporel:
    print("\n" + "=" * 80 + "\nPARTIE 5B : SURCOÛT DE NORME MESURÉ (oracle, analyse seule)\n" + "=" * 80)
    ks_pool = [((digest_h + alpha_reelle * int(R_OF[i])) * pow(int(S_OF[i]), -1, modulo_q)) % modulo_q
               for i in pool_temporel]


    def surcout_reel(f, m, n_tir=400, seed=1):
        """Moyenne de log2||v|| sur des tirages du pool, moins la prédiction synthétique."""
        _, half, w = params_f(f)
        rng = random.Random(seed); vals = []
        for _ in range(n_tir):
            sub = rng.sample(ks_pool, m)
            v2 = sum((w * (k - half)) ** 2 for k in sub) + alpha_reelle ** 2 + modulo_q ** 2
            vals.append(0.5 * math.log2(v2))
        pred = math.log2(modulo_q) + 0.5 * math.log2((m + 4) / 3)
        return float(np.mean(vals)) - pred


    print(f"surcoût mesuré f=8, m=35 : {surcout_reel(8, 35):+.2f} bit   (attendu ≈ +0,10)")
    print(f"surcoût mesuré f=6, m=55 : {surcout_reel(6, 55):+.2f} bit   (attendu ≈ +0,35)")
    k7 = [k for k, i in zip(ks_pool, pool_temporel) if FUITE_OF[i] == 7]
    if k7:
        print(f"signatures à 7 bits ({len(k7)}) : k/2^248 dans [{min(k7) / 2**248:.4f} ; {max(k7) / 2**248:.4f}]")
    for f in (8, 6):
        _, half, _ = params_f(f)
        e_all = np.mean([((k - half) / half) ** 2 for k in ks_pool])
        print(f"f={f} : E[(δ/B)²] sur le pool = {e_all:.3f}  (uniforme : 0,333)")


# =====================================================================
# PARTIE 6 : ANALYSE QUALITATIVE DE LA SÉLECTION
# =====================================================================
print("\n" + "=" * 80 + "\nPARTIE 6 : ANALYSE QUALITATIVE\n" + "=" * 80)
ncols = 3 if ORACLE_ANALYSE else 1
fig, axes = plt.subplots(1, ncols, figsize=(5.5 * ncols, 4.5), squeeze=False)
axes = axes[0]
axes[0].hist(df_clean["duration"], bins=60, alpha=0.4, color="#95a5a6", label="Population", edgecolor="none")
axes[0].hist(df_clean.loc[pool_temporel, "duration"], bins=30, alpha=0.7, color="#2980b9", label="Pool retenu",
             edgecolor="black", linewidth=0.3)
axes[0].axvline(THRESHOLD_8BIT, color="red", linestyle="--", linewidth=2, label="Seuil")
axes[0].set_title("Durées : pool vs population", fontweight="bold")
axes[0].set_xlabel("Durée (cycles)"); axes[0].set_ylabel("Effectif"); axes[0].legend()
if ORACLE_ANALYSE:
    pool_f = df_clean.loc[pool_temporel, "fuite_bits"]
    bins = np.arange(0, 15)
    axes[1].bar(bins, [(pool_f == b).sum() for b in bins], color="#2980b9", edgecolor="black", linewidth=0.5)
    axes[1].axvline(7.5, color="#2ecc71", linestyle=":", label="hypothèse f = 8"); axes[1].legend()
    axes[1].set_title("[ORACLE] Fuite du pool", fontweight="bold")
    axes[1].set_xlabel("Bits à zéro en tête"); axes[1].set_ylabel("Effectif")
    n_range = list(range(10, 301, 10))
    cumul = [df_clean.loc[top300[:n], "fuite_bits"].mean() for n in n_range]
    axes[2].plot(n_range, cumul, color="#2980b9", linewidth=2, marker="s", markersize=4)
    axes[2].axhline(8, color="#2ecc71", linestyle=":", label="8 bits"); axes[2].legend()
    axes[2].set_title("[ORACLE] Fuite moyenne des N plus rapides", fontweight="bold")
    axes[2].set_xlabel("N signatures"); axes[2].set_ylabel("Fuite moyenne (bits)")
plt.tight_layout(); plt.savefig("Fig_6_Analyse_Qualitative.png"); plt.show()


# =====================================================================
# PARTIE 7 : DÉMONSTRATION — récupération + double validation
# =====================================================================
print("\n" + "=" * 80 + "\nPARTIE 7 : DÉMONSTRATION (clé publique + signatures)\n" + "=" * 80)
m_demo = 40
if len(pool_temporel) >= m_demo:
    for graine in range(5):
        rng = np.random.default_rng(graine)
        sel = [int(i) for i in rng.choice(pool_temporel, size=m_demo, replace=False)]
        ok, cle = attaque_hnp_lll(sel, 8)
        if ok:
            v_pub = ec_mul(cle) == CLE_PUBLIQUE_Q
            v_sig = [verifier_signature_ecdsa(cle, R_OF[i], S_OF[i], digest_h) for i in sel[:5]]
            print(f"   m={m_demo}, graine {graine} : clé retrouvée | Q'==Q : {v_pub} | "
                  f"signatures reproduites (5 premières) : {sum(v_sig)}/5")
            break
    else:
        print(f"   aucune récupération sur 5 tirages à m={m_demo}")
else:
    print("   pool trop petit pour la démonstration")


# --- Diagramme du pipeline ---
fig, ax = plt.subplots(figsize=(10, 10)); ax.set_xlim(0, 10); ax.set_ylim(0, 12); ax.axis("off")
def _boite(x, y, w, h, txt, col):
    ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=col, edgecolor="black", linewidth=1.5, alpha=0.9, zorder=2))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=11, fontweight="bold", zorder=3)
def _fleche(y1, y2):
    ax.annotate("", xy=(5, y2), xytext=(5, y1), arrowprops=dict(arrowstyle="-|>", color="#2c3e50", lw=2), zorder=1)
_boite(3.0, 10.6, 4.0, 0.9, "Mesures de durée ECDSA\n(observables)", "#d6eaf8")
_boite(3.0, 8.8, 4.0, 1.0, "Filtrage temporel\ndurée < seuil", "#aed6f1")
_boite(2.8, 7.0, 4.4, 1.0, "Pool retenu\n(tirage de m signatures)", "#aed6f1")
_boite(2.8, 5.2, 4.4, 1.0, "Base HNP (§5.5)\nhypothèse f (uniforme ou pondérée)", "#f9e79f")
_boite(2.8, 3.4, 4.4, 1.0, "Réduction LLL", "#f5cba7")
_boite(2.8, 1.6, 4.4, 1.0, "Validation : Q' = cand·G == Q ?\n+ contrôle de signatures", "#f1948a")
_boite(2.8, 0.1, 4.4, 0.9, "Clé privée retrouvée", "#82e0aa")
for y1, y2 in ((10.6, 9.8), (8.8, 8.0), (7.0, 6.2), (5.2, 4.4), (3.4, 2.6), (1.6, 1.0)):
    _fleche(y1, y2)
plt.savefig("Fig_7_Diagramme_Pipeline.png"); plt.show()


# =====================================================================
# RÉSUMÉ FINAL
# =====================================================================
print("\n" + "=" * 80 + "\nRÉSUMÉ FINAL\n" + "=" * 80)
print(f"{'f':>3} | {'m prédit':>8} | {'m50 synth.':>10} | {'m95 synth.':>10} | {'m50 réel':>8} | {'m95 réel':>8}")
for f, reel in ((8, reel8), (6, reel6)):
    s50, s95 = seuils(res_syn[f]) if res_syn.get(f) else (None, None)
    r50, r95 = seuils(reel) if reel else (None, None)
    print(f"{f:>3} | {m_theorique(f):>8.1f} | {fmt(s50):>10} | {fmt(s95):>10} | {fmt(r50):>8} | {fmt(r95):>8}")
if res_bkz:
    print("\nSeuils synthétiques selon la réduction (m50 / m95) :")
    for (f, beta), taux in res_bkz.items():
        m50, m95 = seuils(taux)
        print(f"   f={f} {'LLL' if beta is None else 'BKZ-' + str(beta):<7} : {fmt(m50)} / {fmt(m95)}")
print("\nDécision d'attaque : validation par la clé publique Q' == Q. Analyse oracle désactivée dans cette version publique.")