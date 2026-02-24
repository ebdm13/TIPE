# Simulation accoustique d'une guitare

## Introduction et enjeux
La technique majoritèrement utilisée pour créer des instruments virtuels réaliste est le sampling
(Echantillonage en français). Cette technique consiste grossièrement a enregistrer toutes les notes à
différentes dynamiques puis à les rejouées le moment venue. Bien que très réaliste, cette méthode comporte plusieurs
défauts. Tout d'abord, elle demande relativement beaucoup de mémoire, plusieurs gigaoctets pour un seul instrument et 
n'est pas très flexible. Cela peut sembler bête, mais quand on utilise cette méthode, changer d'instrument veut dire qu'il
faut réenregister toutes les notes à plusieurs dynamiques différentes, ce qui est très fastudieux. La synthèse physique
en revanche à beaucoup moins de limitation de ce côté. Avec un modèle de guitare, on peut simuler n'importe quelle guitare !
De plus, les modèles ne sont souvant pas très lourd en mémoire. Cependant ils demandent souvent plus de resources computationel.
L'enjeu de ce TIPE vous l'aurez commpris est de créer un modèle physique d'une guitare pour en syntétiser le son d'une manière réaliste
et efficace.

## Première modélisation
On s'intéresse à la modélisation d'une corde en une dimension.
On suppose la corde sans raideur.
Sans frottement, l'élongation $y(x,t)$ de la corde vérifie l'équation des ondes aussi appelée équation de d'Alembert:

$$
\boxed{ \frac{\partial ^2y}{\partial x^2}(x,t) = \frac{1}{c^2}\frac{\partial ^2y}{\partial t^2}(x,t)}
$$

Pour résoudre cette équation numériquement on a plusieurs choix.
Le premier et le plus répendu et la méthode des différences finis.
Le problème de cette méthode et qu'elle fait apparaitre des relations de 
récurances très longues qui peuvent être coûteuses à calculer et de plus,
cette relation de récurances n'est pas vraiment interprétable physiquement.
Enfin, cette méthode n'est pas très flexible si on rajoute du frottement par exemple,
il faux recalculer à la main toute la relation de récurrence. 

## La modélisation par guides d'onde

On s'intéresse donc à la modélisation par guides d'onde.
On peut montrer grâce à un changement de variable astucieux que les solutions
de l'équation ci-dessus sont de la forme:

$$
y(x,t) = f(x+ct) + g(x-ct)
$$

(où f et g sont des fonctions quelconques)

On observe donc l'élongation est la somme d'une onde progressive: g(x-ct) et d'une onde régressive: f(x+ct).

On passe les calculs, et les justifications théoriques, mais
on modélise l'onde progressive et régressive par deux lignes de delai.
On peut se représenter une ligne de délai comme un tableau qui représente l'état de l'onde à l'instant
t, et où chaque case correspond à un point de l'espace.
Ainsi, pour une propagation progessive, il suffit de déqualer toutes les valeurs d'un cran à droite à chaque pas de temps.

En rajoutant les conditions aux bords, i.e $\forall t, y(0, t) = y(L, t) = 0$ où $L$ est la longueur de la corde, 
On peut modéliser la corde comme la boucle rétroactive ci-dessous:

\begin{figure}[H]
    \centering
        \includegraphics[width=1\textwidth]{rigid_t.png}
\end{figure}


## Convolution IR

## Avancement actuel

## Sources principales
- [Une conférence intéressante](https://www.youtube.com/watch?v=sxt5rxF_PdI)
- [La bible de la synthèse accoustique](https://ccrma.stanford.edu/~jos/pasp)
- [Exemples intéressants](https://www.osar.fr/notes/waveguides/)
- [d'autes exemples](https://ccrma.stanford.edu/~jos/pasp/Sound_Examples.html)
- [d'autres sources](https://ccrma.stanford.edu/~jos/wg.html)
