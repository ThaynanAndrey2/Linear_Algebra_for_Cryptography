# Capítulo 2 · Matrizes e transformações lineares

[⬅ Capítulo 1](01-vetores-e-espacos-vetoriais.md) · [Índice](../README.md) · [Capítulo 3 ➡](03-sistemas-lineares-e-eliminacao.md)

## 2.1 Transformações lineares

> **Definição 2.1.** $T:V\to W$ é *linear* se $T(au+bv)=aT(u)+bT(v)$.

Fixadas bases, toda transformação linear $T:K^n\to K^m$ é a multiplicação por uma matriz $A\in K^{m\times n}$ cuja $j$-ésima coluna é $T(e_j)$:

$$T(x)=Ax=x_1a_1+\dots+x_na_n.$$

A segunda forma é a mais útil para a intuição: **$Ax$ é uma combinação linear das colunas de $A$**, com pesos dados por $x$. Geometricamente, a grade quadriculada vira uma grade de paralelogramos, e o quadrado unitário vira o paralelogramo gerado pelas colunas.

![Figura 2.1](../figuras/fig_2_1_transformacao_linear.png)

*Figura 2.1. As colunas de $A$ são as imagens de $e_1$ e $e_2$. As setas verde e roxa são autovetores ([Capítulo 9](09-autovalores-e-svd.md)): só mudam de tamanho, por fatores 3 e 1.*

## 2.2 Produto de matrizes é composição

Se $T(x)=Ax$ e $S(y)=By$, então $S(T(x))=(BA)x$, com $(BA)_{ij}=\sum_k B_{ik}A_{kj}$. Por isso o produto é associativo, mas em geral não comutativo.

Uma rede neural de várias camadas **sem** não linearidades seria um único produto de matrizes, ou seja, uma única transformação linear. Uma cifra de blocos cujas rodadas fossem todas lineares também colapsaria numa só matriz, e um atacante a recuperaria resolvendo um sistema linear. Nos dois casos, **é a não linearidade (ReLU, S-box) que dá poder ao sistema**.

## 2.3 Núcleo, imagem e posto

> **Definição 2.2.** Para $A\in K^{m\times n}$: o *núcleo* é $\mathrm{Nuc}\ A=\lbrace x: Ax=0\rbrace$; a *imagem* é $\mathrm{Im}\ A=\mathrm{span}(\text{colunas})$; o *posto* é $\dim\mathrm{Im}\ A$.
>
> **Teorema 2.3 (Posto-nulidade).** $\dim\mathrm{Nuc}\ A+\mathrm{posto}\ A=n$.

> 🔐 **Na criptografia 2.4 — quantas chaves são equivalentes?** Se uma parte linear do sistema calcula $y=Ak$ a partir da chave $k\in\mathbb{F}_2^n$, chaves que diferem por um vetor do núcleo produzem a mesma saída. Há exatamente $2^{\dim\mathrm{Nuc}\ A}=2^{\ n-\mathrm{posto}\ A}$ chaves por classe. **Posto baixo é redução direta do espaço de chaves efetivo.**

## 2.4 Inversa e determinante

Sobre um corpo, são equivalentes: $A$ invertível; $\mathrm{posto}\ A=n$; $\mathrm{Nuc}\ A=\lbrace0\rbrace$; $\det A\ne0$. Sobre $\mathbb{R}$, $|\det A|$ é o fator pelo qual $A$ multiplica áreas e volumes. Vale $\det(AB)=\det A\det B$ e, para $2\times2$,

```math
\begin{pmatrix}a&b\\c&d\end{pmatrix}^{-1}=\frac{1}{ad-bc}\begin{pmatrix}d&-b\\-c&a\end{pmatrix}.
```

## 2.5 Matrizes sobre anéis: $\mathbb{Z}_n$ e $\mathbb{Z}$

> **Teorema 2.5 (Inversibilidade sobre anéis comutativos).** $A$ com entradas num anel comutativo $R$ é invertível sobre $R$ se e somente se $\det A$ é uma unidade de $R$. Em particular:
> 1. sobre $\mathbb{Z}_n$: $A$ é invertível $\iff \gcd(\det A,n)=1$;
> 2. sobre $\mathbb{Z}$: $A$ tem inversa inteira $\iff \det A=\pm1$ (matrizes **unimodulares**, o grupo $GL_n(\mathbb{Z})$).

*Prova.* A adjunta $\mathrm{adj}\ A$ tem entradas em $R$ e $A\ \mathrm{adj}\ A=(\det A)I$. Se $\det A$ é unidade, $A^{-1}=(\det A)^{-1}\mathrm{adj}\ A$. Reciprocamente, $\det A\det A^{-1}=1$. $\square$

O item 1 decide quais chaves da cifra de Hill são válidas. O item 2 é o coração da teoria de reticulados: **duas bases geram o mesmo reticulado exatamente quando diferem por uma matriz unimodular** ([Capítulo 7](07-reticulados.md)).

## 💻 No código

- `inv_mod_matriz2` no [Código 2](../codigos/codigo_02_cifra_de_hill.py) aplica o Teorema 2.5 e recusa chaves com $\gcd(\det,26)\neq1$.
- No [Código 7](../codigos/codigo_07_ggh_babai.py), a matriz $U$ tem $\det U=1$: a base pública e a privada geram o mesmo reticulado.

## ✏️ Exercícios

1. Mostre que, se todas as rodadas de uma cifra de 64 bits fossem afins sobre $\mathbb{F}_2$ ($y=A_ix+k_i$), a cifra inteira seria $y=Ax+c$. Quantos pares de texto claro e cifrado bastam para recuperar $A$ e $c$?
2. A matriz $`\begin{pmatrix}2&3\\1&4\end{pmatrix}`$ é invertível sobre $\mathbb{Z}_{26}$? E sobre $\mathbb{Z}_{27}$?
3. Dê uma matriz $2\times2$ inteira, diferente de $\pm I$, com determinante 1, e verifique que sua inversa é inteira.
4. Use posto-nulidade para mostrar que um sistema homogêneo com mais incógnitas que equações sempre tem solução não nula.

[Respostas](respostas.md#capítulo-2)
