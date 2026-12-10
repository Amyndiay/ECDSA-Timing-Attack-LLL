# ECDSA-Timing-Attack-LLL

Reproduction expérimentale d'une attaque temporelle contre ECDSA à partir de
fuites partielles sur les nonces et de la réduction de réseaux euclidiens (LLL).

Ce dépôt accompagne le mémoire de Master MS2E :

> **Cryptanalyse d'ECDSA par réduction de réseaux : exploitation de fuites
> partielles sur les nonces à l'aide de l'algorithme LLL**

Il organise l'expérience autour du chargement de `rawdata.csv`, du filtrage
temporel, de la construction HNP, de la réduction LLL/BKZ et de la validation
d'un candidat par la clé publique.

## Sécurité et périmètre de publication

- Aucune clé privée n'est incluse dans ce dépôt.
- L'analyse oracle (calcul rétrospectif des nonces et des fuites à partir d'une
  clé privée) est désactivée dans la version publique.
- La clé publique P-256 `Q` doit être fournie séparément via `ECDSA_QX` et
  `ECDSA_QY` (coordonnées hexadécimales, sans `0x`). Le script ne la dérive
  jamais d'une clé privée.
- Le fichier `rawdata.csv` n'est pas fourni. Vérifier les conditions de
  redistribution du jeu de données TPM-FAIL avant de le publier ou de le
  partager.
- Le digest `DIGEST_H` est conservé comme valeur par défaut du prototype fourni,
  mais il faut confirmer qu'il correspond bien au message signé par chaque
  ligne. Si les messages diffèrent, le code doit être adapté pour charger un
  digest par signature.

## Arborescence

```text
ECDSA-Timing-Attack-LLL/
├── README.md
├── requirements.txt
├── .gitignore
├── src/
│   └── attaque_tpm_fail.py
├── notebooks/
│   └── lancement_colab.ipynb
└── results/                 # figures et résultats générés, non versionnés par défaut
```

## Installation

Python 3.10 ou 3.11 recommandé. `fpylll` peut nécessiter les bibliothèques
système GMP et MPFR.

Sur Debian/Ubuntu :

```bash
sudo apt-get update
sudo apt-get install -y libgmp-dev libmpfr-dev
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Exécution locale

Définir les chemins et les coordonnées de la clé publique :

```bash
export RAWDATA="/chemin/vers/rawdata.csv"
export ECDSA_QX="coordonnee_x_de_Q_en_hexadecimal"
export ECDSA_QY="coordonnee_y_de_Q_en_hexadecimal"
# Facultatif : digest hexadécimal sans 0x
export DIGEST_H="b39eaeb437e33087132f01c2abc60c6a16904ee3771cd7b0d622d01061b40729"
python src/attaque_tpm_fail.py
```

Le script attend le format CSV du jeu de données utilisé dans le prototype :
colonnes 1 et 2 pour `r` et `s` (hexadécimaux), colonne 5 pour la durée mesurée.
Vérifier le schéma réel du fichier avant exécution.

Pour un test rapide, la variable `QUICK=1` réduit les grilles expérimentales :

```bash
QUICK=1 python src/attaque_tpm_fail.py
```

## Chaîne d'attaque

Le script reproduit les étapes suivantes :

1. Chargement des signatures brutes depuis `rawdata.csv`.
2. Nettoyage des mesures lentes aberrantes par médiane et MAD.
3. Sélection temporelle des signatures les plus rapides.
4. Construction des contraintes HNP à partir des signatures retenues.
5. Construction de la base de réseau de dimension `(m+2) × (m+2)`.
6. Réduction de la base par LLL, avec comparaison BKZ sur les instances
   synthétiques.
7. Extraction des candidats pour la clé privée `d`.
8. Validation finale par la relation publique `dG = Q`.

## Reproductibilité

- Les graines aléatoires sont fixées dans plusieurs expériences du script.
  Consigner aussi la version de Python, `fpylll`, GMP/MPFR et le système
  utilisé.
- Les résultats dépendent du jeu de données exact, de son prétraitement, de la
  clé publique et du digest configurés.
- Les expériences synthétiques servent à étudier le problème HNP algébrique.
  Elles ne constituent pas à elles seules une simulation complète de signatures
  ECDSA réelles.
- Les seuils empiriques `m50` et `m95` sont des résultats observés sur un nombre
  fini d'essais, pas des garanties théoriques.
- La validation finale par `Q' = cand·G == Q` est le critère cryptographique
  indépendant de l'heuristique de sélection.

## Résultats de référence

Sur le jeu TPM-FAIL `intel-root` :

- 34 467 signatures brutes ;
- 164 signatures retenues après filtrage temporel ;
- hypothèse `f = 8` : `m50 = 35`, `m95 = 38` avec LLL ;
- validation complète de la clé privée à `m = 40` ;
- hypothèse `f = 6` : `m50 = 58`, sans atteindre `m95` sur la grille testée ;
- configuration pondérée `{6,7,8}` : `m50 = 42`, `m95 = 46`.

Ces valeurs sont propres au jeu de données, au filtrage et aux paramètres
retenus. Elles ne doivent pas être généralisées sans réévaluation.

## Avant toute publication

1. Confirmer la licence et les conditions d'accès au dataset.
2. Vérifier le digest utilisé pour chaque signature.
3. Vérifier les coordonnées publiques `Qx` et `Qy` avec la source de référence.
4. Exécuter le notebook ou le script dans un environnement propre et archiver
   les versions des dépendances.
5. Ajouter les figures et tableaux uniquement après une exécution reproductible,
   sans données privées.

## Citation

## Citation

Si vous utilisez ce code dans un travail académique ou technique, merci de le
citer comme suit :

> Ndiaye, A. (2026). *ECDSA-Timing-Attack-LLL : cryptanalyse d'ECDSA par
> réduction de réseaux et exploitation de fuites partielles sur les nonces*
> [Code source]. GitHub.
> https://github.com/Amyndiay/ECDSA-Timing-Attack-LLL

## Avertissement

Ce dépôt est destiné à la recherche, à l'enseignement et à l'évaluation de la
robustesse des implémentations ECDSA. Il ne doit pas être utilisé pour attaquer
des systèmes sans autorisation explicite.
