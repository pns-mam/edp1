![PNS](https://raw.githubusercontent.com/pns-mam/edp1/master/logo-pns.png)

## MAM4

# EDP1
# 2026-27
# Exam CC no. 2 (corrigé)

**Durée 2H00. Documents et objets connectés non autorisés. Tous les exercices sont indépendants.
Le barème prévisionnel est indiqué pour chaque exercice. Rendre sur deux copies séparées les exercices 1 et 2 d'une part, 3 et 4 d'autre part.**

## Exercice 1 (4 points)

On considère l'équation des ondes

$$ u_{tt}(t, x) - c^2 u_{xx}(t, x) = 0, $$

avec $c > 0$, et le schéma implicite à trois niveaux en temps

$$ \frac{u_j^{n+1}-2u_j^n+u_j^{n-1}}{\Delta t^2} - c^2\,\frac{u_{j+1}^{n+1}-2u_j^{n+1}+u_{j-1}^{n+1}}{\Delta x^2} = 0. $$

On suppose $u$ solution aussi régulière que nécessaire.

### 1.1

Montrer que le schéma est consistant, d'ordre $1$ en temps et $2$ en espace, et donner le terme principal de l'erreur de consistance en fonction de $u_{xxt}$.

**Réponse.** Développements de Taylor au point $(t_n, x_j)$. Pour la différence seconde en temps (les termes impairs se compensent) :

$$ \frac{u(t_{n+1},x_j)-2u(t_n,x_j)+u(t_{n-1},x_j)}{\Delta t^2} = u_{tt} + \frac{\Delta t^2}{12}u_{tttt} + O(\Delta t^4). $$

Pour la différence seconde en espace, évaluée à l'instant $t_{n+1}$ :

$$ \frac{u(t_{n+1},x_{j+1})-2u(t_{n+1},x_j)+u(t_{n+1},x_{j-1})}{\Delta x^2} = u_{xx}(t_{n+1},x_j) + \frac{\Delta x^2}{12}u_{xxxx}(t_{n+1},x_j) + O(\Delta x^4), $$

avec, en redéveloppant en temps autour de $t_n$,

$$ u_{xx}(t_{n+1},x_j) = u_{xx} + \Delta t\,u_{xxt} + \frac{\Delta t^2}{2}u_{xxtt} + O(\Delta t^3), \qquad u_{xxxx}(t_{n+1},x_j) = u_{xxxx} + O(\Delta t). $$

Comme $u_{tt} - c^2u_{xx} = 0$, l'erreur de consistance vaut

$$ \varepsilon_j^n = -c^2\Delta t\,u_{xxt} + \Delta t^2\left( \frac{1}{12}u_{tttt} - \frac{c^2}{2}u_{xxtt} \right) - \frac{c^2\Delta x^2}{12}u_{xxxx} + \cdots $$

Le schéma est donc consistant, d'ordre $1$ en temps (le coefficient $-c^2u_{xxt}$ de $\Delta t$ n'est pas nul en général) et $2$ en espace.

### 1.2

Montrer que le terme principal s'écrit $-\Delta t\,u_{ttt}$ et qu'aucun choix du rapport $\Delta t/\Delta x$ ne l'annule. Comparer avec ce que l'on obtient pour le schéma explicite correspondant (où le terme en espace est évalué à l'instant $t_n$).

**Réponse.** Comme $u_{tt} = c^2u_{xx}$, on a $c^2u_{xxt} = \partial_t(c^2u_{xx}) = u_{ttt}$, donc le terme principal est $-\Delta t\,u_{ttt}$. Il ne dépend pas de $\Delta x$ : aucune relation entre $\Delta t$ et $\Delta x$ ne peut l'annuler, et l'ordre en temps est $1$ quel que soit le rapport $\Delta t/\Delta x$. Pour le schéma explicite correspondant (terme en espace évalué à $t_n$), le terme en $\Delta t$ n'apparaît pas : l'erreur de consistance est $\frac{c^2}{12}\left( c^2\Delta t^2 - \Delta x^2 \right)u_{xxxx} + \cdots$, d'ordre $2$ en temps et en espace, et le terme principal s'annule pour $c\Delta t = \Delta x$. L'implicitation coûte donc un ordre de consistance en temps.

### 1.3

Déduire de la question 1.1 l'équation équivalente du schéma à l'ordre $\Delta t$ (on néglige les termes d'ordre $\Delta t^2$ et $\Delta x^2$).

**Réponse.** D'après 1.1, une solution du schéma vérifie, aux termes d'ordre $\Delta t^2$ et $\Delta x^2$ près, $u_{tt} - c^2u_{xx} - c^2\Delta t\,u_{xxt} = 0$, *i.e.* l'équation équivalente

$$ u_{tt} - c^2u_{xx} = c^2\Delta t\,u_{xxt}. $$

Le second membre est le terme correctif d'ordre $\Delta t$ : le schéma approche en fait une équation des ondes avec un terme dissipatif $c^2\Delta t\,u_{xxt}$ (qui s'écrit aussi $\Delta t\,u_{ttt}$ d'après 1.2).

## Exercice 2 (5 points)

On considère l'équation d'advection

$$ u_t(t, x) + V u_x(t, x) = 0, $$

avec $V > 0$, et des schémas aux différences finies sur la droite entière, $j \in \mathbf{Z}$. On note $\sigma := V\Delta t/\Delta x > 0$ et $\|u^n\|_\infty := \sup_{j \in \mathbf{Z}} |u_j^n|$.

### 2.1

On considère le schéma décentré amont

$$ \frac{u_j^{n+1}-u_j^n}{\Delta t} + V \frac{u_j^n-u_{j-1}^n}{\Delta x} = 0. $$

Montrer que ce schéma est stable en norme $L^\infty$ si $\sigma \le 1$. Montrer que, si $\sigma > 1$, il ne l'est pas (on pourra considérer la donnée initiale $u_j^0 = (-1)^j$).

**Réponse.** Le schéma s'écrit

$$ u_j^{n+1} = (1-\sigma)\,u_j^n + \sigma\,u_{j-1}^n. $$

Si $\sigma \le 1$, les coefficients $1-\sigma$ et $\sigma$ sont positifs et de somme $1$ : $u_j^{n+1}$ est une combinaison convexe de $u_j^n$ et $u_{j-1}^n$, donc

$$ |u_j^{n+1}| \le (1-\sigma)|u_j^n| + \sigma|u_{j-1}^n| \le \|u^n\|_\infty. $$

En passant au supremum en $j$, $\|u^{n+1}\|_\infty \le \|u^n\|_\infty$, d'où $\|u^n\|_\infty \le \|u^0\|_\infty$ par récurrence (principe du maximum discret).

Si $\sigma > 1$, pour $u_j^0 = (-1)^j$ on a $u_j^1 = (1-\sigma)(-1)^j + \sigma(-1)^{j-1} = (1-2\sigma)(-1)^j$, et par récurrence $u_j^n = (1-2\sigma)^n(-1)^j$. Comme $|1-2\sigma| = 2\sigma - 1 > 1$, on obtient $\|u^n\|_\infty = (2\sigma-1)^n\|u^0\|_\infty$, qui croît géométriquement : le schéma n'est pas stable en norme $L^\infty$. La condition $\sigma \le 1$ est donc nécessaire et suffisante.

### 2.2

On considère le schéma décentré aval

$$ \frac{u_j^{n+1}-u_j^n}{\Delta t} + V \frac{u_{j+1}^n-u_j^n}{\Delta x} = 0. $$

Montrer que ce schéma n'est stable en norme $L^\infty$ pour aucune valeur de $\sigma > 0$ (on pourra considérer la donnée initiale $u_j^0 = (-1)^j$).

**Réponse.** Le schéma s'écrit $u_j^{n+1} = (1+\sigma)\,u_j^n - \sigma\,u_{j+1}^n$ : un des coefficients est négatif, ce n'est pas une combinaison convexe. Pour $u_j^0 = (-1)^j$,

$$ u_j^1 = (1+\sigma)(-1)^j - \sigma(-1)^{j+1} = (1+2\sigma)(-1)^j, $$

et par récurrence $u_j^n = (1+2\sigma)^n(-1)^j$, soit $\|u^n\|_\infty = (1+2\sigma)^n\|u^0\|_\infty > \|u^0\|_\infty$ pour tout $\sigma > 0$ et $n \ge 1$. Le schéma est instable quel que soit $\sigma > 0$ : il utilise l'information du mauvais côté (la solution est transportée de la gauche vers la droite).

### 2.3

On considère le schéma décentré amont implicite

$$ \frac{u_j^{n+1}-u_j^n}{\Delta t} + V \frac{u_j^{n+1}-u_{j-1}^{n+1}}{\Delta x} = 0. $$

On suppose que la suite $u^{n+1}$ est bornée. Montrer que $\|u^{n+1}\|_\infty \le \|u^n\|_\infty$, sans condition sur $\sigma$. Que peut-on en conclure, par comparaison avec la question 2.1 ?

**Réponse.** Le schéma s'écrit $(1+\sigma)\,u_j^{n+1} = u_j^n + \sigma\,u_{j-1}^{n+1}$. Pour tout $j$,

$$ (1+\sigma)|u_j^{n+1}| \le |u_j^n| + \sigma|u_{j-1}^{n+1}| \le \|u^n\|_\infty + \sigma\|u^{n+1}\|_\infty. $$

Le membre de droite ne dépend pas de $j$ : en passant au supremum à gauche (tout est fini car $u^{n+1}$ est bornée),

$$ (1+\sigma)\|u^{n+1}\|_\infty \le \|u^n\|_\infty + \sigma\|u^{n+1}\|_\infty \iff \|u^{n+1}\|_\infty \le \|u^n\|_\infty. $$

Le schéma implicite est donc stable en norme $L^\infty$ pour tout $\sigma > 0$, c'est-à-dire sans aucune restriction sur $\Delta t$, alors que le schéma explicite de la question 2.1 exige $\sigma \le 1$. Le prix à payer est la résolution à chaque pas d'un système (ici bidiagonal) au lieu d'une simple mise à jour.

## Exercice 3 (5 points)

On considère l'équation des ondes

$$ u_{tt}(t, x) - c^2 u_{xx}(t, x) = 0, $$

avec $c > 0$, sans se préoccuper des conditions aux limites. On note $\sigma := c\Delta t/\Delta x$ et $\varphi := 2\pi\xi\Delta x$.

### 3.1

Pour $u$ assez régulière, on pose $v := u_t$, $w := c\,u_x$ et $U := (v, w)$ (vecteur colonne). Montrer que

$$ U_t + A U_x = 0 \quad \text{avec} \quad A = \begin{pmatrix} 0 & -c \\ -c & 0 \end{pmatrix}. $$

**Réponse.** Comme $u$ est régulière, $u_{xt} = u_{tx}$ et

$$ v_t = u_{tt} = c^2 u_{xx} = c\,w_x, \qquad w_t = c\,u_{xt} = c\,v_x, $$

*i.e.* $v_t - c\,w_x = 0$ et $w_t - c\,v_x = 0$, soit $U_t + AU_x = 0$ avec la matrice $A$ de l'énoncé.

### 3.2

On considère, pour ce système avec $U_j^n \in \mathbf{R}^2$, le schéma explicite centré

$$ \frac{U_j^{n+1}-U_j^n}{\Delta t} + A \frac{U_{j+1}^n-U_{j-1}^n}{2\Delta x} = 0. $$

On cherche des solutions de la forme $U_j^n = \hat U^n(\xi)\,e^{2i\pi\xi j\Delta x}$. Calculer le facteur d'amplification $a(\xi)$, défini par $\hat U^{n+1}(\xi) = a(\xi)\hat U^n(\xi)$, et ses valeurs propres. Montrer que le schéma n'est stable au sens $L^2$ pour aucune valeur de $\sigma > 0$.

**Réponse.** En injectant le mode de Fourier et en divisant par $e^{2i\pi\xi j\Delta x}$,

$$ \hat U^{n+1} = \hat U^n - \frac{\Delta t}{2\Delta x}\,A\left( e^{i\varphi} - e^{-i\varphi} \right)\hat U^n, \quad \text{soit} \quad a(\xi) = I - i\,\frac{\Delta t}{\Delta x}\sin\varphi\,A. $$

La matrice $A$ est symétrique réelle, de polynôme caractéristique $\det(A - \mu I) = \mu^2 - c^2$ : ses valeurs propres sont $\mu = \pm c$. Les valeurs propres de $a(\xi)$ sont donc $1 - i\,\frac{\Delta t}{\Delta x}\sin\varphi\,\mu$ pour $\mu = \pm c$, *i.e.* $1 \mp i\sigma\sin\varphi$, de module $\sqrt{1 + \sigma^2\sin^2\varphi}$. Comme $A$ est symétrique, $a(\xi)$ est normale (polynôme en $A$) : sa norme $\|\cdot\|_2$ est égale à son rayon spectral, et la stabilité au sens $L^2$ équivaut à $\rho(a(\xi)) \le 1$ pour tout $\xi$. Or, pour $\varphi = \pi/2$ (*i.e.* $\xi = 1/(4\Delta x)$), $\rho(a(\xi)) = \sqrt{1+\sigma^2} > 1$ dès que $\sigma > 0$ : la condition de von Neumann n'est satisfaite pour aucun $\sigma > 0$, le schéma est instable. (C'est le même phénomène que pour l'advection scalaire.)

### 3.3

On considère le schéma centré implicite

$$ \frac{U_j^{n+1}-U_j^n}{\Delta t} + A \frac{U_{j+1}^{n+1}-U_{j-1}^{n+1}}{2\Delta x} = 0. $$

Avec les mêmes notations, montrer que $a(\xi)$ est bien définie et calculer ses valeurs propres. Montrer que le schéma est stable au sens $L^2$ pour tout $\sigma > 0$.

**Réponse.** En injectant le mode de Fourier, $\hat U^{n+1} - \hat U^n + i\,\frac{\Delta t}{\Delta x}\sin\varphi\,A\,\hat U^{n+1} = 0$, soit

$$ \left( I + i\,\frac{\Delta t}{\Delta x}\sin\varphi\,A \right)\hat U^{n+1} = \hat U^n. $$

La matrice $M(\xi) := I + i\,\frac{\Delta t}{\Delta x}\sin\varphi\,A$ est inversible : ses valeurs propres sont $1 \pm i\sigma\sin\varphi$, de module $\ge 1$, donc non nulles. Ainsi $a(\xi) = M(\xi)^{-1}$, dont les valeurs propres sont

$$ \frac{1}{1 \pm i\sigma\sin\varphi}, \qquad \text{de module} \quad \frac{1}{\sqrt{1 + \sigma^2\sin^2\varphi}} \le 1. $$

Donc $\rho(a(\xi)) \le 1$ pour tout $\xi$ et tout $\sigma > 0$, et comme $a(\xi)$ est normale (inverse d'un polynôme en $A$ symétrique), le schéma est stable au sens $L^2$ sans condition sur $\sigma$ : l'implicitation stabilise le schéma centré, instable en explicite (question 3.2).

## Exercice 4 (6 points)

Cet exercice porte sur les codes Julia des TP 1 (advection) et 2 (chaleur).

### Partie A : TP 1, équation d'advection périodique

On résout $u_t + V u_x = 0$ sur $]0,1[$, $V > 0$, avec conditions aux limites périodiques, sur la grille $x_j = j\Delta x$, $\Delta x = 1/J$, $j = 0,\dots,J-1$, jusqu'au temps final fixé `tf`. Dans les extraits de cette partie, `σ` désigne le nombre de Courant $V\Delta t/\Delta x$. Le code suivant est fourni :

```julia
nsteps(J, σ) = ceil(Int, V * tf * J / σ - 1e-9)

function solve(scheme, u0, J, σ)
    N = nsteps(J, σ)
    σe = V * (tf / N) * J
    step = scheme(J, σe)
    u = u0.(grid(J))
    for n in 1:N
        u = step(u)
    end
    return u, N, σe
end

upwind(J, σ) = u -> u - σ * (u - circshift(u, 1))   # circshift(u, 1)[j] = u[j-1]
```

#### 4.1

Que représentent `N` et `σe` ? Montrer que $\sigma_e \le \sigma$ (à la tolérance numérique `1e-9` près). Pourquoi le schéma est-il construit avec `σe` et non avec `σ` ?

**Réponse.** `N` est le nombre de pas de temps, le plus petit entier supérieur ou égal à $V\,tf\,J/\sigma$ (la tolérance `1e-9` évite un pas supplémentaire dû aux erreurs d'arrondi lorsque ce quotient est entier). Le pas de temps est $\Delta t = tf/N$ et `σe` $= V\,(tf/N)\,J = V\Delta t/\Delta x$ est le nombre de Courant effectivement utilisé. Comme $N \ge V\,tf\,J/\sigma$ (à la tolérance près), $\sigma_e = V\,tf\,J/N \le \sigma$. Le schéma est construit avec `σe` car $N$ est entier : le $\Delta t$ réellement utilisé, $tf/N$, est en général différent de $\sigma\Delta x/V$, et seul `σe` donne les bons coefficients du schéma tout en atterrissant exactement au temps `tf` (ce qui permet de comparer à la solution exacte $u_0(x - V\,tf)$). Par ailleurs $\sigma_e \le \sigma$ garantit que la condition de stabilité demandée ($\sigma \le 1$ pour l'amont) reste satisfaite.

#### 4.2

On veut ajouter le schéma explicite centré $u_j^{n+1} = u_j^n - \frac{\sigma}{2}(u_{j+1}^n - u_{j-1}^n)$. Compléter la ligne

```julia
centered(J, σ) = u -> ...                           # à compléter
```

en utilisant `circshift` (on rappelle que `circshift(u, -1)[j] = u[j+1]`).

**Réponse.** La ligne complétée est

```julia
centered(J, σ) = u -> u - σ / 2 * (circshift(u, -1) - circshift(u, 1))
```

### Partie B : TP 2, équation de la chaleur

On considère $u_t - \nu\Delta u = f$ sur un domaine plan $\Omega$ discrétisé en cellules carrées de côté $h$. On rappelle que le système stationnaire $Au = b$ s'écrit, pour chaque cellule $k$,

$$ \frac{\nu}{h^2}\Big( n_k u_k - \sum_{l\sim k} u_l \Big) + \frac{2\nu}{h^2}\,u_k\,\mathbf{1}_{k\in W} = f_k + \frac{2\nu}{h^2}\,u_w\,\mathbf{1}_{k\in W}, $$

où $l \sim k$ désigne les cellules voisines de $k$ dans $\Omega$ (au plus quatre ici), $n_k$ leur nombre et $W$ l'ensemble des cellules de la fenêtre, où la condition $u = u_w$ est imposée au bord de la cellule, à distance $h/2$ de son centre (les murs sont isolants, sans flux). La matrice $A$ est symétrique définie positive, et le problème d'évolution s'écrit $u_t + Au = b$. Dans les extraits de cette partie, `σ` désigne $\nu\Delta t/h^2$. Un extrait de la fonction d'assemblage est :

```julia
for c ∈ findall(mask)
    k = idx[c]
    d = 0.0
    for δ ∈ (CartesianIndex(0, -1), CartesianIndex(0, 1),
             CartesianIndex(-1, 0), CartesianIndex(1, 0))
        n = c + δ
        if checkbounds(Bool, mask, n) && mask[n]     # voisin dans Ω
            push!(rows, k); push!(cols, idx[n]); push!(vals, -ν / h^2)
            d += ν / h^2
        end
    end
    if win[c]                                        # face de Dirichlet
        d += 2ν / h^2
        b[k] += 2ν / h^2 * uw
    end
    push!(rows, k); push!(cols, k); push!(vals, d)
end
```

#### 4.3

Relier cet extrait à l'équation ci-dessus : à quoi correspondent la valeur `-ν / h^2` placée dans `vals` pour chaque voisin, la variable `d` à la fin de la boucle, et les deux lignes `d += 2ν / h^2` et `b[k] += 2ν / h^2 * uw` ?

**Réponse.** Chaque voisin $l \sim k$ dans $\Omega$ contribue au coefficient hors diagonale $A_{kl} = -\nu/h^2$ (`push!(vals, -ν / h^2)`) et ajoute $\nu/h^2$ à `d` : après la boucle sur les voisins, `d` vaut $n_k\nu/h^2$, le coefficient de $u_k$ dans $\frac{\nu}{h^2}\left( n_k u_k - \sum_{l\sim k}u_l \right)$. Les murs isolants (pas de voisin, pas de flux) n'ajoutent rien, d'où $n_k \le 4$ variable. Pour une cellule de la fenêtre ($k \in W$), le flux à travers la face de Dirichlet, à distance $h/2$, est $\nu(u_k - u_w)/(h/2)$, soit après division par $h^2$ le terme $\frac{2\nu}{h^2}(u_k - u_w)$ : `d += 2ν / h^2` donne $\frac{2\nu}{h^2}u_k\mathbf{1}_{k\in W}$ dans le membre de gauche, et `b[k] += 2ν / h^2 * uw` donne $\frac{2\nu}{h^2}u_w\mathbf{1}_{k\in W}$ dans le second membre, `b[k]` valant au départ $f_k$. L'extrait assemble donc exactement la ligne $k$ du système.

#### 4.4

On implémente le $\theta$-schéma $(I + \theta\Delta t A)u^{n+1} = (I - (1-\theta)\Delta t A)u^n + \Delta t\, b$ ($\theta \in [0,1]$) par la fonction suivante, où `Id` est la matrice identité creuse :

```julia
function evolve(θ, σ; T = tf)
    Nt = nsteps(σ, T)
    Δt = T / Nt
    F = ...                       # (a) à compléter
    E = ...                       # (b) à compléter
    u = fill(uw, K)
    for n ∈ 1:Nt
        u = ...                   # (c) à compléter
    end
    return u
end
```

Compléter les lignes (a), (b) et (c) (on utilisera `cholesky(Symmetric(...))` pour la factorisation, et l'opérateur `\` pour résoudre avec elle). Pourquoi la factorisation est-elle calculée avant la boucle en temps ? Pourquoi `cholesky` s'applique-t-il pour $\theta \ge 0$ ?

**Réponse.** Les lignes complétées sont

```julia
F = cholesky(Symmetric(Id + θ * Δt * A))       # (a)
E = Id - (1 - θ) * Δt * A                      # (b)
u = F \ (E * u + Δt * b)                       # (c)
```

La matrice $I + \theta\Delta t A$ ne dépend pas de $n$ (le pas de temps $\Delta t = T/N_t$ est constant) : on la factorise une seule fois, hors de la boucle, et chaque pas ne demande plus que deux résolutions triangulaires creuses, bien moins coûteuses qu'une factorisation. La factorisation de Cholesky s'applique car $I + \theta\Delta t A$ est symétrique et définie positive : si $\lambda_k > 0$ sont les valeurs propres de $A$, celles de $I + \theta\Delta t A$ sont $1 + \theta\Delta t\lambda_k \ge 1$ pour $\theta \ge 0$.

#### 4.5

On admet que la plus grande valeur propre de $A$ vérifie $\lambda_{\max} \le 8\nu/h^2$. Pour $\theta = 0$ (schéma explicite), montrer que $\|I - \Delta t A\|_2 \le 1$ dès que $\sigma \le 1/4$. Que peut-on dire de la stabilité de ce schéma pour $\theta = 1$ (Euler implicite), pour $\sigma$ quelconque ?

**Réponse.** Pour $\theta = 0$, $u^{n+1} = (I - \Delta tA)u^n + \Delta t\,b$, et la différence de deux solutions (ou l'erreur) se propage par $I - \Delta tA$. Cette matrice est symétrique, de valeurs propres $1 - \Delta t\lambda_k$ avec $0 < \lambda_k \le \lambda_{\max} \le 8\nu/h^2$. On a $1 - \Delta t\lambda_k < 1$ et

$$ 1 - \Delta t\lambda_k \ge 1 - \frac{8\nu\Delta t}{h^2} = 1 - 8\sigma \ge -1 \iff \sigma \le \frac{1}{4}. $$

Donc, si $\sigma \le 1/4$, toutes les valeurs propres sont dans $[-1, 1[$ et, la matrice étant symétrique, $\|I - \Delta tA\|_2 = \max_k|1 - \Delta t\lambda_k| \le 1$ : le schéma explicite est stable.

Pour $\theta = 1$, $E = I$ et la propagation se fait par $(I + \Delta tA)^{-1}$, symétrique de valeurs propres $1/(1 + \Delta t\lambda_k) \in\, ]0, 1[$ pour tout $\Delta t > 0$. Donc $\|(I + \Delta tA)^{-1}\|_2 < 1$ pour tout $\sigma$ : le schéma d'Euler implicite est inconditionnellement stable.
