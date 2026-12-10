# TPM-FAIL — étude du filtrage temporel et de l'attaque HNP (P-256)

Ce dépôt contient une version nettoyée du script expérimental fourni pour le mémoire. Il organise l'expérience autour du chargement de `rawdata.csv`, du filtrage temporel, de la construction HNP, de la réduction LLL/BKZ et de la validation d'un candidat par la clé publique.

## Sécurité et périmètre de publication

- Aucune clé privée n'est incluse dans ce dépôt.
- L'analyse oracle (calcul rétrospectif des nonces/fuites à partir d'une clé privée) est désactivée dans la version publique.
- La clé publique P-256 `Q` doit être fournie séparément via `ECDSA_QX` et `ECDSA_QY` (coordonnées hexadécimales, sans `0x`). Le script ne la dérive jamais d'une clé privée.
- Le fichier `rawdata.csv` n'est pas fourni. Vérifier les conditions de redistribution du jeu de données TPM-FAIL avant de le publier ou de le partager.
- Le digest `DIGEST_H` est conservé comme valeur par défaut du prototype fourni, mais il faut confirmer qu'il correspond bien au message signé par chaque ligne. Si les messages diffèrent, le code doit être adapté pour charger un digest par signature.

## Arborescence

```text
ECDSA-Timing-Attack-Public/
├── README.md
├── requirements.txt
├── .gitignore
├── src/
│   └── attaque_tpm_fail.py
├── notebooks/
│   └── lancement_colab.ipynb
└── results/                 # figures/résultats générés, non versionnés par défaut
```

## Installation

Python 3.10 ou 3.11 recommandé. `fpylll` peut nécessiter les bibliothèques système GMP et MPFR.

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
export ECDSA_QX="coordonnée_x_de_Q_en_hexadécimal"
export ECDSA_QY="coordonnée_y_de_Q_en_hexadécimal"
# Facultatif : digest hexadécimal sans 0x
export DIGEST_H="b39eaeb437e33087132f01c2abc60c6a16904ee3771cd7b0d622d01061b40729"
python src/attaque_tpm_fail.py
```

Le script attend le format CSV du jeu de données utilisé dans le prototype : colonnes 1 et 2 pour `r` et `s` (hexadécimaux), colonne 5 pour la durée mesurée. Vérifier le schéma réel du fichier avant exécution.

Pour un test rapide, la variable `QUICK=1` réduit les grilles expérimentales :

```bash
QUICK=1 python src/attaque_tpm_fail.py
```

## Reproductibilité

- Les graines aléatoires sont fixées dans plusieurs expériences du script ; consigner aussi la version de Python, `fpylll`, GMP/MPFR et le système utilisé.
- Les résultats dépendent du jeu de données exact, de son prétraitement, de la clé publique et du digest configurés.
- Les expériences synthétiques servent à étudier le problème HNP algébrique. Elles ne constituent pas à elles seules une simulation complète de signatures ECDSA réelles.
- Les seuils empiriques `m50`/`m95` sont des résultats observés sur un nombre fini d'essais, pas des garanties théoriques.
- La validation finale par `Q' = cand·G == Q` est le critère cryptographique indépendant de l'heuristique de sélection.

## Avant toute publication

1. Confirmer la licence et les conditions d'accès au dataset.
2. Vérifier le digest utilisé pour chaque signature.
3. Vérifier les coordonnées publiques `Qx`, `Qy` avec la source de référence.
4. Exécuter le notebook/script dans un environnement propre et archiver les versions des dépendances.
5. Ajouter les figures et tableaux uniquement après une exécution reproductible, sans données privées.

## Citation

Après publication, citer une version immuable (tag Git ou DOI Zenodo), par exemple :

> Ndiaye, A. (2026). *TPM-FAIL — étude du filtrage temporel et de l'attaque HNP (P-256)* [Code source]. GitHub. Version `v1.0.0`.

Remplacer cette référence par l'URL réelle du dépôt et, idéalement, un DOI Zenodo une fois le dépôt publié.
# ECDSA-Timing-Attack-LLL
