# Comprendre le test du modèle Janus, pas à pas

Cette page explique, sans formalisme, ce qui a été fait dans ce dépôt et pourquoi la
conclusion est solide. Aucune connaissance de cosmologie n'est nécessaire. Les détails
techniques et le code sont dans le [README](../README.md).

---

## 1. La question

Tout modèle cosmologique prédit comment l'univers s'est dilaté au cours du temps. Cette
histoire de l'expansion se traduit en une prédiction très concrète : **à quelle distance se
trouve un objet dont la lumière a été décalée vers le rouge d'une quantité donnée**.

On sait mesurer ces distances de plusieurs façons indépendantes. La question est donc
simple : **les distances prédites par le modèle Janus correspondent-elles aux distances
mesurées ?**

## 2. Ce que prédit le modèle Janus

On n'a rien inventé. On est parti des équations publiées par les auteurs eux-mêmes :

- la solution « ère de la matière » a = α² ch²(u) (D'Agostini & Petit 2018, et article EPJC
  de 2024) ;
- leur loi de conservation de l'énergie (équation 96 de l'article EPJC de 2024).

Elles donnent une loi d'expansion avec un seul paramètre réglable, noté **q₀**. Les auteurs
ont publié la valeur **q₀ = −0,087**. On a vérifié que cette loi redonne exactement leur
propre formule distance–décalage (équation 22 de l'article de 2018). Autrement dit,
**c'est bien leur modèle qui est testé, pas une version déformée**.

## 3. Les trois façons de mesurer les distances

Imaginez que vous voulez reconstituer le trajet d'une voiture sans compteur. Vous pouvez :

1. **Mesurer sa vitesse à différents moments.** C'est ce que font les *chronomètres
   cosmiques* : on mesure directement la vitesse d'expansion à différentes époques grâce à
   l'âge des étoiles dans des galaxies passives.
2. **Regarder des lampes de puissance connue.** Les *supernovae de type Ia* sont des
   explosions d'étoiles qui brillent toutes à peu près pareil. Plus elles paraissent faibles,
   plus elles sont loin. On en utilise deux grands catalogues indépendants : **Pantheon+**
   (1590 supernovae) et **DES** (1820 supernovæ).
3. **Utiliser une règle graduée.** Les galaxies ont tendance à se placer à une distance
   caractéristique les unes des autres, une « trace » laissée par l'univers primordial
   (les *BAO*). Cette règle a la même taille partout. En la regardant à différentes
   distances, on mesure la géométrie de l'univers. Les mesures les plus précises au monde
   sont celles du relevé **DESI** (2025).

Ces trois méthodes reposent sur des physiques différentes. Si un modèle est juste, elles
doivent toutes être d'accord avec lui.

## 4. Laisser au modèle toutes ses chances

Deux quantités sont mal connues : la puissance exacte des « lampes » (les supernovae) et la
longueur exacte de la « règle » (les BAO). Ces quantités dépendent de choses que le modèle
Janus ne décrit pas, comme l'univers primordial.

On ne les a donc **pas fixées** : on les a laissées **libres**, et c'est l'ajustement qui
choisit leur meilleure valeur pour chaque modèle. Le test ne porte alors que sur la
*forme* de l'histoire de l'expansion, et pas sur des hypothèses qui viendraient du modèle
standard. C'est plus de liberté que l'article de 2018 ne s'en était accordé.

## 5. Comment on compare un modèle aux données

Pour chaque mesure, on regarde de combien la prédiction rate, en unités de l'incertitude de
la mesure. On additionne ces écarts (au carré) : ce total s'appelle le **χ²**
(« chi-deux »). Plus il est petit, mieux le modèle colle aux données.

Mais un χ² seul ne veut rien dire : il faut le **comparer à celui d'un autre modèle, sur
les mêmes données, avec le même nombre de paramètres libres**. C'est exactement ce que
l'article de 2018 n'avait pas fait. Ici, la référence est le modèle standard (ΛCDM), ajusté
de la même manière, avec le même nombre de paramètres.

## 6. Vérifier l'outil avant de s'en servir

Avant de tester Janus, on a vérifié que le code **retrouve les résultats publiés** par les
équipes DESI, Pantheon+, DES, et les autres, avec le modèle standard. C'est le même principe
que de vérifier une balance avec un poids connu avant de peser quelque chose. Tous ces
contrôles sont dans le README (section *Validation*). Si le code avait un défaut, ils
l'auraient montré.

## 7. Les résultats

**Avec les supernovae seules**, sans aucune BAO :
- la valeur publiée q₀ = −0,087 est rejetée dans chacun des deux catalogues, à environ
  4,7σ (une chance sur plusieurs centaines de milliers que ce soit un hasard) ;
- même avec q₀ libre, le modèle standard fait nettement mieux, dans les deux catalogues.

**Avec les BAO de DESI seules** :
- le modèle standard explique les mesures presque parfaitement (χ² ≈ 12 pour 13 mesures) ;
- Janus avec la valeur publiée donne χ² ≈ 2389 : les distances prédites ratent les
  distances mesurées de 20 à 40 %.

**Le point le plus parlant : les mesures se contredisent sous Janus.**
Chaque méthode, prise séparément, choisit sa propre valeur de q₀ :
- les supernovae veulent q₀ ≈ −0,02 ;
- les BAO veulent q₀ ≈ +0,10.

Il n'existe **aucune** valeur de q₀ qui satisfasse les deux. Avec le modèle standard, au
contraire, toutes les méthodes s'accordent sur les mêmes valeurs. C'est comme trois témoins
indépendants : s'ils racontent la même histoire avec une hypothèse et des histoires
incompatibles avec une autre, c'est l'hypothèse qui est en cause, pas les témoins.

## 8. On a essayé de sauver le modèle

Peut-être que la version publiée est trop rigide ? On a donné **toute liberté** au
« secteur jumeau » : densité libre, et comportement libre au cours du temps. Résultat :

- si on impose que ce secteur ait une **densité négative** (l'idée centrale de Janus),
  l'ajustement le réduit à zéro : les données préfèrent qu'il n'existe pas ;
- si on l'autorise à avoir une **densité positive**, l'ajustement reconstruit exactement
  la matière noire et l'énergie noire du modèle standard.

Les données ne rejettent donc pas seulement la version publiée : elles rejettent toute la
famille des modèles où une masse négative remplace la matière noire et l'énergie noire
dans l'expansion.

## 9. Ce qui tient dans Janus

L'idée qu'une seconde population de matière puisse façonner la répartition de la matière
ordinaire (en la repoussant dans des parois et des filaments) **n'est pas rejetée** par les
mesures de croissance des structures. Les simulations à deux populations, refaites ici en
trois dimensions, reproduisent ce mécanisme. Mais il ne fonctionne que pour des valeurs de
q₀ que les mesures de distance excluent. Le mécanisme est intéressant ; l'univers qu'il
suppose n'est pas le nôtre.

## 10. Pourquoi l'ajustement de 2018 semblait bon

L'article de 2018 obtenait un χ² « excellent » sur 740 supernovæ. Mais :

1. presque n'importe quelle loi d'expansion raisonnable obtient un χ² de ce niveau avec
   des supernovae ; seule la **comparaison** avec un autre modèle est informative, et elle
   n'a pas été faite ;
2. les paramètres d'étalonnage des supernovae avaient été **repris de l'analyse du modèle
   standard** au lieu d'être laissés libres (c'est écrit dans la section 4 de l'article).

Avec les catalogues actuels, l'étalonnage libre et la comparaison faite, le modèle
standard l'emporte nettement.

## 11. « DESI confirme Janus » ?

Une note de janvier 2026 affirme que DESI confirme Janus, parce que DESI suggère que
« l'énergie noire était plus importante dans le passé » et que l'accélération de Janus
diminue avec le temps. La note ne compare aucune mesure. Et les deux histoires sont en
réalité opposées :

- dans l'analyse de DESI, l'univers **freinait** jusqu'à z ≈ 0,8 ; ensuite l'accélération a augmenté,
  et elle semble ralentir légèrement depuis peu (maximum vers z ≈ 0,2) ;
- dans Janus, l'accélération est **positive à toute époque** et grandit en remontant dans le passé,
  sans jamais de phase de freinage (équation a²ä = constante, présente dans tous les articles du modèle).

Les mesures de DESI portent justement sur l'époque où ces deux histoires diffèrent le plus.
C'est pour cela qu'elles sont les données qui rejettent Janus le plus fortement.

## 12. Ce qui pourrait changer le verdict

Le test porte sur la loi d'expansion publiée. Il serait à refaire si les auteurs
proposaient :
- une **autre loi d'expansion**, calculée à partir de leurs équations, qui reproduise à la
  fois les supernovæ et les BAO ;
- un **modèle de l'univers primordial** donnant des prédictions chiffrées ;

Le code peut tester une nouvelle loi en quelques minutes.

Deux tests futurs, totalement indépendants des données utilisées ici, trancheront de toute
façon :
- la **dérive des décalages spectraux**, mesurable par le futur télescope européen ELT :
  Janus et le modèle standard prédisent des signes **opposés** ;
- les **sirènes gravitationnelles** (fusions d'étoiles à neutrons vues par les ondes
  gravitationnelles), qui mesurent les distances sans supernovae ni BAO.

## 13. Vérifier par soi-même

Tout est public : les données, le code, les résultats et les figures. Les instructions
pour tout refaire sont dans le README (section *Reproducing*). Les objections prévisibles
(« les BAO supposent le modèle standard », « la règle n'est pas fixe », etc.) ont chacune
une réponse dans la section *Anticipated objections*.

On n'a pas besoin de faire confiance à l'auteur de ce dépôt : il suffit de relancer les
calculs.
