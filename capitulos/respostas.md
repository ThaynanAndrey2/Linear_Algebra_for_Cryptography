# Respostas dos exercícios

[⬅ Índice](../README.md)

As respostas marcadas com ✅ são conferidas automaticamente em [`tests/test_codigos.py`](../tests/test_codigos.py) ou impressas por algum dos programas.

## Capítulo 1

1. $3^4=81$ vetores; com peso 2: $\binom42\cdot2^2=24$.
2. O determinante da matriz formada por esses vetores é 2: zero em $\mathbb{F}_2$ (dependentes; de fato, a soma dos três é $0$) e não nulo em $\mathbb{F}_3$. ✅ (Código 1)
3. 0,5; 0,375; 0,3281; 0,2891. A probabilidade de uma matriz binária aleatória ser invertível converge rapidamente para $\approx0{,}289$. ✅
4. Se $x_i\neq z_i$, então $x_i\neq y_i$ ou $y_i\neq z_i$; cada posição contada à esquerda é contada pelo menos uma vez à direita.

## Capítulo 2

1. A composição de afins é afim. Há $64\cdot64+64=4160$ incógnitas binárias e cada par dá 64 equações: 65 pares bastam se as diferenças $x_i-x_0$ forem independentes.
2. $\det=5$; como $\gcd(5,26)=\gcd(5,27)=1$, é invertível nos dois casos.
3. Por exemplo, $`\begin{pmatrix}2&1\\1&1\end{pmatrix}^{-1}=\begin{pmatrix}1&-1\\-1&2\end{pmatrix}`$.
4. $\dim\mathrm{Nuc}\ A=n-\mathrm{posto}\ A\ge n-m>0$.

## Capítulo 3

1. `TEXT` cifra para `RGWL`. ✅ (Código 2)
2. $\det K=2$ e $\gcd(2,26)=2$: $K$ não é invertível módulo 26, logo não há como decifrar de forma única. ✅
3. $20+\binom{20}{2}=210$ equações linearmente independentes.
4. Após escalonar $[A\mid b]$, o sistema é incompatível se e só se algum pivô cai na última coluna. ✅ (implementado em `resolver_mod`)

## Capítulo 4

1. $b\cdot S(x)=(A^\top b)\cdot x+b\cdot c$; logo $a=A^\top b$, com viés $\pm\tfrac12$.
2. Com $p_i=\tfrac12+\varepsilon_i$: $\Pr[X_1\oplus X_2=0]=p_1p_2+(1-p_1)(1-p_2)=\tfrac12+2\varepsilon_1\varepsilon_2$.
3. $`H_2=\begin{pmatrix}1&1&1&1\\1&-1&1&-1\\1&1&-1&-1\\1&-1&-1&1\end{pmatrix}`$; $H_1^2=2I$ e $(A\otimes B)^2=A^2\otimes B^2$. ✅ (verificado para $H_3$)
4. O período é 31 (o polinômio $x^5+x^3+1$ é primitivo). ✅ (Código 3)

## Capítulo 5

1. $G=(1\ 1\ 1)$, $`H=\begin{pmatrix}1&1&0\\1&0&1\end{pmatrix}`$; corrige 1 erro.
2. A síndrome é a soma de duas colunas de $H$, que é uma terceira coluna; o decodificador "corrige" a posição errada e produz três bits errados. Com $d=3$ só há garantia para $t=1$. ✅ (Código 6)
3. Se $k$ colunas fossem dependentes, haveria $m\neq0$ com $mG$ nulo nessas posições, e então $\mathrm{wt}(mG)\le n-k<d$.
4. Cerca de $2^{143}$ tentativas para o Prange puro; os algoritmos refinados reduzem bastante esse expoente. ✅ (Código 6)

## Capítulo 6

1. $b_2^{\ast}=(-0{,}4;\ 1{,}2)$; $\lVert b_1^{\ast}\rVert\ \lVert b_2^{\ast}\rVert=\sqrt{10}\sqrt{1{,}6}=4=|\det B|$. ✅
2. $P^2=A(A^\top A)^{-1}(A^\top A)(A^\top A)^{-1}A^\top=P$; $(I-P)^2=I-P$ e $A^\top(I-P)=0$.
3. $\eta=\varepsilon w/\lVert w\rVert_2$. Para $w=(1,\dots,1)$: $\varepsilon\sqrt d$ contra $\varepsilon d$.

## Capítulo 7

1. O produto é $`\begin{pmatrix}16&3\\5&1\end{pmatrix}`$, com determinante 1 e inversa $`\begin{pmatrix}1&-3\\-5&16\end{pmatrix}`$.
2. Paralelogramos gerados por $(1,0)$ e $(3,1)$ centrados nos pontos de $\mathbb{Z}^2$: inclinados e alongados, embora o reticulado seja o mais simples possível.
3. $\sqrt{500/(2\pi e)}\cdot3329^{1/2}\approx312$.
4. Em geral, mais trocas e uma base final igual ou melhor; $\delta$ maior aproxima o LLL de uma redução mais forte, a um custo maior. *No exemplo de dimensão 3 do Código 8, os dois valores de $\delta$ fazem as mesmas 9 trocas e chegam a $\mathbb{Z}^3$; a diferença aparece em dimensões maiores.* ✅ (Código 8)

## Capítulo 8

1. Colunas $(1,2,0,0)$, $(0,1,2,0)$, $(0,0,1,2)$, $(15,0,0,1)$; o produto corresponde a $a(x)\cdot x=x+2x^2$. ✅
2. Se o erro é conhecido, $b-e=As$ e a eliminação gaussiana resolve. O erro precisa ser secreto e aleatório.
3. $|r^\top e|\le2m<q/4\approx832{,}25$: até $m=416$. ✅ (Código 9)
4. $17^{128}\equiv3328\equiv-1$ e $17^{256}\equiv1\pmod{3329}$. ✅ (Código 10)

## Capítulo 9

1. Autovalores $\varphi,\psi=\frac{1\pm\sqrt5}{2}$; $F_k=(\varphi^k-\psi^k)/\sqrt5$. ✅
2. $Q^\top Q=I$, cujos autovalores são todos 1.
3. $\lVert v\rVert=\lVert Uv\rVert=|\lambda|\ \lVert v\rVert$.
4. $\kappa\approx1{,}3$ para a base boa e $\approx1877$ para a ruim (bases $V$ e $W$ do **Código 7**). Para comparação, a base "feia" do Código 8 tem $\kappa\approx2\cdot10^7$. ✅

## Capítulo 10

1. $H\otimes H=\tfrac12H_2$.
2. $F_4^2$ é a permutação $|x\rangle\mapsto|-x\bmod4\rangle$. ✅
3. $|u_1\rangle=\tfrac12\big(|1\rangle-i|7\rangle-|4\rangle+i|13\rangle\big)$; aplicando $U_7$ ($1\to7\to4\to13\to1$), obtém-se $i|u_1\rangle$. ✅ (Código 11)
4. $\frac\pi4 2^{64}\approx2^{63{,}7}$ iterações, contra $2^{127}$ tentativas em média na busca exaustiva.

## Capítulo 11

1. Diferencie $\tfrac12\sum_i\big(\sum_jW_{ij}x_j-y_i\big)^2$ em relação a $W_{ij}$.
2. $P_kx\perp(I-P_k)x$; aplique Pitágoras.
3. Para qualquer $R$ invertível $k\times k$, $(DR)(R^{-1}E)=DE$: só o subespaço é determinado.
4. $d_M^2=1/4+1/0{,}01=100{,}25$, logo $d_M\approx10{,}0$, contra $\sqrt2\approx1{,}41$ na distância euclidiana. ✅ (Código 12)

## Capítulo 12

1. $\eta^\star=(0{,}1;\ -0{,}1;\ 0{,}1)$ e ganho $0{,}6$. ✅ (Código 13)
2. Gaste todo o orçamento no atributo de maior $|w_i|$: é um ataque **esparso**, que altera um único atributo.
3. $\mathrm{IG}_1=\mathrm{IG}_2=x_1x_2/2$, cuja soma é $f(x)-f(0)$. ✅ (Código 13)
4. $\mathrm{Lip}\le2\cdot1{,}5\cdot3=9$; raio certificado $0{,}9/9=0{,}1$. ✅ (Código 13)
