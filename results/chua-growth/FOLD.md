# Arbitrarily long codes at one fixed return scale

[Layer growth](EXPONENTIAL.md) · [Knot calculation](LIFTS.md) · [Decoding](CODES.md) · [Return construction](../chua-torus-coexistence/LOCALIZATION.md)

Choose the length $n$ of a physical return block **once**. Then allow its period $d$ to grow without limit. A continuation estimate based on a single forward evaluation of $d$ returns would lose precision exponentially. We instead solve for all the intermediate points at the same time, with one scalar equation left over. That equation has a uniformly curved fold.

## Maps and words

Use the [analytic rescaling](../chua-torus-coexistence/LOCALIZATION.md#4-checking-both-hénon-remainders) for the asymmetric tangency. In that proof the fixed excursion length is $L$, the number of local steps is $j$, and $n=j+L$. The uncut block map in scaled section coordinates is

$$
B_a(X,Y)=(X^2+a+Y+E,\ b(X+F))=(P,G_2).
$$

Here $b<0$ because the physical return is orientation preserving and the determinant divided by $-b$ tends uniformly to 1. The errors $E,F$ and the constant $b$ tend to zero in the norms there as $j\to\infty$. The physical parameter is affine in $a$, with absolute slope

$$
s_n=|d\beta/da|=|q|^2/|AD|>0
$$

in the notation of the rescaling. For fixed $n$, $s_n$ is a constant independent of $d$.

It suffices below to assume that $E,G_2$ and all their individual partial derivatives through order three in $(X,Y,a)$ are at most $\epsilon=2^{-128}$ in absolute value on $[-3,3]^2\times[-2.01,-1.99]$. Also require $\|F\|_{C^1}<1/100$ there and the convergence conditions for the physical tube in the [satellite proof](../chua-torus-coexistence/SATELLITES.md). The small numbers simplify estimates. They are sufficient conditions, with no numerical threshold for $n$ asserted.

Select a fixed integer $G\ge300$. Use any code of length $d$ starting with $C R L^G R$, with no further $C$ and with at most two consecutive $L$ after the prefix. $R$ denotes a negative abscissa, $L$ a positive one, and $C$ a distinguished point near zero. These are letters for the scaled map, distinct from the marks on the physical voltage trace. The closing step leads back to $C$. The [binary words](CODES.md) are a subset.

## 1. A uniform inverse

Set $\xi_0=\xi_d=0$. Read positions $d-1$ down to 1, taking

$$
\xi_i=\pm\sqrt{2+\xi_{i+1}}
$$

with the indicated signs. This satisfies all the scalar equations except possibly the first, from $C$ to position 1. Since $L$ occurs at most twice in succession in the tail, for $G+1\le i<d$ we have

$$
|\xi_i|\le u=\sqrt{2+\sqrt{2+\sqrt2}}<1.962,\qquad
|\xi_i|\ge\sqrt{2-u}>0.19.
$$

For $1\le i\le G$ we have $|\xi_i|\ge\sqrt2$. Iterating the positive square root $G$ times toward 2 gives $|\xi_1+2|\le4\cdot2^{-G}$ since $2-\sqrt{2+x}=(2-x)/(2+\sqrt{2+x})$.

Let $D_{i,k}=\prod_{\ell=i}^{i+k-1}2\xi_\ell$ with $1\le i$ and $i+k\le d$. In the tail the exact doubling identity gives

$$
|D_{i,k}|=2^k\frac{\sqrt{4-\xi_{i+k}^2}}{\sqrt{4-\xi_i^2}} .
$$

Thus every subproduct, including the prefix by multiplication, satisfies

$$
2^k/8\le |D_{i,k}|\le 8\cdot 2^G 2^k .
$$

Fix $X_0=X_d=t$, $|t|\le2^{-32}$, $|a+2|\le2^{-42}$. Impose $Y_d=Y_0$ and solve these $2d-1$ equations for $z=(X_1,\ldots,X_{d-1},Y_0,\ldots,Y_{d-1})$:

$$
X_{i+1}-P(X_i,Y_i)=0\quad(1\le i<d),\qquad
Y_{i+1}-G_2(X_i,Y_i)=0\quad(0\le i<d).
$$

Write $M$ for the derivative in $z$ and $M_0$ for the reference matrix at $(\xi,0)$ without errors. Use the maximum norm with its induced row sum norm. In the reference solve the second rows give the $Y$ corrections independently. Back substitution in the first rows costs at most $2\sum_{k\ge1}8\cdot2^{-k}=16$ in inverse norm, so $\|M_0^{-1}\|\le16$. On the closed ball of radius $2^{-20}$ around $(\xi,0)$ we have $\|M-M_0\|\le2\cdot2^{-20}+2\epsilon$.

The residual at the center is bounded by $2^{-32}+2^{-42}+\epsilon$. The iteration subtracting $M_0^{-1}$ times the residual contracts the ball into itself. Its unique solution differs from the center by less than $2^{-26}$, and $\|M^{-1}\|<17$. These estimates hold under scaling of both errors toward zero. Smooth dependence and bounded derivatives of $z$ through order three follow by implicit differentiation. Each row has only a bounded number of inputs, so these constants are independent of $d$.

## 2. The remaining equation

Define
$$
R(t,a)=X_1-P(t,Y_0).
$$
At the reference solution
$$
X_{1,a}=-\sum_{k=1}^{d-1}D_{1,k}^{-1}.
$$
The sum with the indicated minus sign tends to $1/3$ as the initial positive run grows. For $k\le16$ the first $k$ factors have magnitudes within $8\cdot2^{16-G}$ of 4 and only the first is negative. The remaining tail has absolute value at most $8\cdot2^{-16}$. At the true solution $\|M-M_0\|<2^{-24}$, so changing the derivative solve costs at most $17(16\cdot2^{-24}+\epsilon)$ in maximum norm. Including the dependence of $P(t,Y_0)$ gives

$$
-0.68<R_a<-0.65.
$$

Here are details on the $t$ derivatives. For $r,s\in\{a,t\}$, the implicit solves give $\|z_r\|<18$, $\|z_{rs}\|<2^{15}$. Indeed the first right side has norm at most $1+\epsilon$ and the second at most $2\cdot18^2+9\epsilon\cdot18^2$ before applying $M^{-1}$. In particular the $Y$ derivatives are bounded by $60\epsilon$ and $2^{17}\epsilon$, respectively, using their own equations. In the first rows use the true diagonal $P_{X,i}$. Its subproducts have modulus at least $1.99^k/8$ since each factor differs from $2\xi_i$ by less than $2^{-24}$ and $|2\xi_i|>0.38$.

For $1\le i<d$, back substitution from $X_{d,t}=1$ therefore gives
$$
|X_{i,t}|\le 8(1.99)^{-(d-i)}+ 2^{10}\epsilon .
$$
For $X_{1,tt}$ start with zero terminal derivative. The right side in row $i$ has magnitude at most $2|X_{i,t}|^2+2^{19}\epsilon$. In the first half of the sum use the preceding decay estimate, and after $d/2$ use $|X_{i,t}|<18$ and the inverse subproduct from 1. Since $d\ge303$, we obtain
$$
|R_t+2t|<2^{-100},\qquad |R_{tt}+2|<2^{-80},\qquad
|R_{at}|,\ |R_{aa}|<2^{17}.
$$

At $(0,-2)$ the residual is smaller than $4\cdot2^{-G}+40\epsilon$ by the same contraction at that point. Consequently for every allowed $t$ there is exactly one $a=a(t)$ in the stated interval with $R=0$. All these orbits have least block period $d$, since only position 0 has $|X|<0.1$. The [confinement argument](../chua-torus-coexistence/LOCALIZATION.md#5-confinement-and-return-to-the-physical-flow) carries primitivity back to the physical flow, including at the neutral endpoints. Implicit differentiation gives
$$
|a'|<2^{-29},\qquad -3.2<a''<-2.8.
$$
There is a unique maximum at $t_f$, with $|t_f|<2^{-100}$. All statements so far are uniform over the allowed words.

## 3. Converting a fold to a whole window

Write $D,\tau$ for the determinant and trace of $D B_a^d$ along the cycle. In particular $0<D\le(8\epsilon)^d$. Take the full cyclic system including row 0. Its determinant in the state variables has absolute value $|\det(I-D B_a^d)|$ by eliminating the successive points with identity pivots. Eliminating the rows solved in Section 1 instead gives $|\det M|\cdot |R_t|$. The signed equality differs only by a fixed permutation sign. Hence

$$
\sigma(t)=\frac{1-\tau+D}{1+D}
          =\Lambda(t)a'(t),\qquad
\Lambda(t)=\pm\frac{\det M\,R_a}{1+D}.
$$

The sign is fixed throughout the chart. Strict attraction is equivalent to $0<\sigma<2$. The midpoint $\sigma=1$ has trace zero, so both transverse multipliers have modulus $\sqrt D$.

There are constants $c_1,c_2>0$ with
$$
c_1\,1.99^d < |\Lambda(t)| < c_2\,2.01^d,\qquad
\left|(\log|\Lambda|)'\right|=O(d).
$$
Indeed $|\det M_0|=|D_{1,d-1}|$ and $M_0^{-1}M-I$ has norm below $2^{-20}$. Multiply the bounds $1\pm2^{-20}$ on the eigenvalue moduli in dimension $2d-1$. The upper constant can depend on the fixed $G$. For the logarithmic derivative use $\operatorname{tr}(M^{-1}M')$ and the uniform derivative bounds. The derivative of $D$ is bounded by the product rule with each undifferentiated one-step determinant bounded by $8\epsilon$.

All points with $|\sigma|\le3$ lie within $O(1.99^{-d})$ of $t_f$. Throughout that neighborhood $|\Lambda(t)|/|\Lambda(t_f)|=1+O(d\,1.99^{-d})$, and
$$
\sigma'=\Lambda\left(a''+a'\Lambda'/\Lambda\right)
$$
never vanishes for large $d$. Thus there is a unique strict interval from the maximum $\sigma=0$ to $\sigma=2$ on the attracting side. The two endpoints have multipliers $+1$ and $-1$ respectively. Since the periodic points remain primitive and the strict continuation is locally unique, this is the full classical interval through the selected sink.

Writing $V_f=|\Lambda(t_f)|$ and $\kappa_f=|a''(t_f)|$, Taylor expansion gives the width in the physical control
$$
\boxed{W=s_n\,\frac{2}{\kappa_f V_f^2}
\left(1+O(d/V_f)\right)}.
$$
In detail, for $0\le\sigma\le2$, $|t-t_f|=O(1/V_f)$ by the preceding estimate, then $|\Lambda|/V_f=1+O(d/V_f)$. Using the uniformly bounded third derivative gives
$$
a(t_f)-a(t)=\frac{\sigma^2}{2\kappa_f V_f^2}
\left(1+O(d/V_f)\right).
$$
All errors here are uniform over the chosen words at fixed $n,G$. In particular the span of $1/2\le\sigma\le3/2$ has asymptotic fraction $1/2$ of the whole width. There all three Schur margins $1-D,1-\tau+D,1+\tau+D$ are at least $1/2$. Consequently each design has an interval with this safety margin of length at least $c_n(2.01)^{-2d}$ in $\beta$, for some $c_n>0$ (with $G$ fixed). The whole width is at most $C_n(1.99)^{-2d}$.

This formula uses derivatives at the individual fold. It applies to many different codes of the same length. It is independent of the earlier [one-excursion width law](../chua-torus-width/README.md).

## 4. Continuation for the braid calculation

At a fixed $t$ in the chart scale the corrections continuously by replacing $E$ by $s E$ and $G_2$ by $s b(X+sF)$, $1\ge s\ge0$. If necessary choose $n$ larger at the outset so the same derivative bounds hold for this path. Solve the same last equation for $a_s(t)$. Now move $t$ to zero in the limiting scalar system. All marked cycles remain primitive, by separation of the distinguished point. The path is used for a calculation of the braid of the block map. No stability assertion is needed during this deformation. See [the lift argument](LIFTS.md).
