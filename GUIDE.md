# Guide du projet (pour le binôme, à retirer avant de publier)

## 0. À faire avant tout
1. **Faire valider le jeu de données** par l'enseignant : la consigne l'exige.
2. Vérifier la règle du cours sur l'usage d'une IA et la respecter (déclaration si demandée).
3. **Réécrire les interprétations avec vos mots** et refaire les calculs clés à la main. Si vous
   ne savez pas défendre une ligne, supprimez-la.
4. Mettre vos noms (`report/rapport.tex`, `README.md`).
5. Dépôt **privé** jusqu'à la note.

## 1. Pourquoi le VIX et pas le S&P 500
| | Log-rendements S&P 500 (PDF fourni) | log VIX |
|---|---|---|
| Autocorrélation | quasi nulle | forte, structure ARMA réelle |
| Prévision | ne bat guère la moyenne | comparable à une marche aléatoire, gain mesurable |
| Saisonnalité | rien à dire | effet jour de semaine |
| Lien métier | actions | volatilité implicite, dérivés sur indice |

Reprendre le même sujet que l'exemple serait aussi risqué vis-à-vis du plagiat.

Faiblesses de l'exemple, à ne pas reproduire : tableau annoncé mais absent du texte, aucune figure
visible, choix de l'ARMA(1,1) sans critère affiché, résultats de prévision sans chiffres,
formules comme « généralement » à la place d'un résultat.

## 2. Chaîne logique (à savoir réciter)
1. Données positives, dispersion croissante avec le niveau -> log.
2. Pas de tendance (R² d'environ 0,01). ACF lente -> persistance forte : stationnaire ou racine unitaire ?
3. On garde les deux pistes : niveau et différences. ADF (hors cours) rejette la racine unitaire.
4. Effet jour de semaine -> décomposition moyenne mobile + coefficients saisonniers.
5. Grille ARMA, BIC, causalité et inversibilité.
6. Résidus : décorrélés, mais ni indépendants ni gaussiens.
7. Test 2023-2026 contre marche aléatoire ; Diebold-Mariano.
8. Ablation : la saisonnalité ne sert pas en prévision. On le dit.

## 3. Correspondance avec la grille d'évaluation
| Attendu | Script | Section du rapport |
|---|---|---|
| Présentation des données | 01 | 1 |
| Prétraitement | 01 | 1-2 |
| Stationnarité, tendance, saisonnalité | 02, 05 | 2-3 |
| ARMA(p,q) | 03 | 4-5 |
| Prédiction, apprentissage/test | 04 | 6 |

## 4. Questions d'entretien probables
**Pourquoi le log ?** Stabilise en partie la variance et garantit une prévision positive après
exponentielle. Attention : exp(prévision du log) estime une médiane (sous symétrie), pas la moyenne ;
sous normalité la moyenne est exp(m + s²/2), et la normalité est fausse ici.

**Différence entre bruit faible et fort ?** Faible : centré, variance constante, non corrélé.
Fort : i.i.d. Ici les carrés des résidus sont corrélés, donc pas d'indépendance.

**Un ARMA avec hétéroscédasticité conditionnelle est-il faux ?** Non si la variance
inconditionnelle est finie et constante : un GARCH stationnaire est un bruit blanc faible. La
prévision linéaire reste valable, les intervalles conditionnels ne le sont pas.

**Que signifie la racine à 0,987 ?** Demi-vie d'environ 53 séances. Proche de la racine
unitaire : estimateurs biaisés en échantillon fini et tests peu puissants en général.

**Pourquoi AR ≈ compensation avec MA ?** La racine 0,80 est proche de 0,87 : paramètres
corrélés, peu identifiés. L'ARMA(1,1) est presque aussi bon.

**Pourquoi BIC plutôt qu'AIC ?** Pénalité en log n, plus parcimonieux ; l'AIC vise la prévision,
le BIC la sélection. Ici les deux désignent le même premier modèle en niveau.

**1,8 % de gain à un jour, c'est utile ?** Statistiquement détectable, économiquement non démontré.

**Peut-on trader ce retour à la moyenne ?** Pas avec le VIX spot. Il faudrait les futures, leur
structure par terme, le roll et les coûts.

**Pourquoi Diebold-Mariano est-il discutable ici ?** Modèles quasi emboîtés (la marche aléatoire
est proche d'un AR à racine 1) : Clark-West serait plus adapté.

## 5. Limites (avis strict)
- Un ARMA sur le VIX est un projet **élémentaire**. Il ne vous distingue pas seul en entretien ;
  la rigueur (tests, hors-échantillon, limites dites) est ce qui le rend présentable.
- Fenêtre 2010-2026 et coupure à fin 2022 : un seul découpage, pas de validation glissante.
- Paramètres jamais ré-estimés sur le test.
- La variance conditionnelle n'est pas modélisée.

## 6. Extensions, par valeur décroissante pour un stage dérivés sur indice
1. HAR (Corsi) sur la volatilité réalisée, ou futures VIX et structure par terme.
2. GARCH(1,1) codé à la main par maximum de vraisemblance.
3. Ré-estimation glissante et test de Clark-West.

## 7. Mettre sur GitHub
```bash
cd vix-arma
git init && git add . && git commit -m "Initial pipeline"
git branch -M main
git remote add origin git@github.com:VOTRE_COMPTE/vix-arma.git
git push -u origin main
```
Travaillez ensuite chacun par branches et pull requests : l'historique montre qui a fait quoi.
Avant de publier : retirer `GUIDE.md`, vérifier la licence des données, commiter le PDF final.
Aucune licence de code n'est incluse : choisissez-en une ensemble.

## 8. Point à connaître sur la saisonnalité
Sur le test, les variations moyennes par jour sont (en %) : lundi +0,78, mardi -0,16,
mercredi -0,88, jeudi +0,79, vendredi -0,74. Le profil du lundi est plus faible qu'en
apprentissage et le jeudi change nettement. L'effet n'est donc pas très stable.
