# Capítulo 7 · Reticulados

[⬅ Capítulo 6](06-produto-interno-e-projecoes.md) · [Índice](../README.md) · [Capítulo 8 ➡](08-lwe-e-ml-kem.md)

Um reticulado é a versão **discreta** de um espaço vetorial: em vez de todas as combinações lineares reais de uma base, só as combinações **inteiras**. Essa restrição aparentemente pequena cria problemas computacionais que nenhum algoritmo conhecido, clássico ou quântico, resolve de forma eficiente em dimensão alta, e é sobre eles que se apoiam o **ML-KEM** e o **ML-DSA**.

## 7.1 Definições

> **Definição 7.1 (Reticulado).** Dados vetores linearmente independentes $b_1,\dots,b_n\in\mathbb{R}^m$, colunas de $B$, o reticulado gerado é
>
> $$\mathcal{L}(B)=\lbrace Bz: z\in\mathbb{Z}^n\rbrace=\Big\lbrace\sum_iz_ib_i: z_i\in\mathbb{Z}\Big\rbrace.$$

> **Teorema 7.2 (Mudança de base).** $\mathcal{L}(B)=\mathcal{L}(B')$ se e somente se $B'=BU$ para alguma matriz unimodular $U\in GL_n(\mathbb{Z})$.

*Prova.* Se $B'=BU$ com $U$ inteira, $\mathcal{L}(B')\subseteq\mathcal{L}(B)$; como $U^{-1}$ também é inteira (Teorema 2.5), vale a inclusão oposta. Reciprocamente, se os reticulados são iguais, $B'=BU$ e $B=B'V$ com $U,V$ inteiras e $UV=I$, logo $\det U=\pm1$. $\square$

Consequentemente, $|\det B|$ não depende da base: é o **determinante** (covolume) $\det\mathcal{L}$, a área do paralelogramo fundamental.

![Figura 7.1](../figuras/fig_7_1_bases_reticulado.png)

*Figura 7.1. O mesmo reticulado com uma base boa (vetores curtos e quase ortogonais) e uma base ruim (vetores longos e quase paralelos). Os paralelogramos fundamentais têm a mesma área.*

## 7.2 Qualidade de uma base

Pela desigualdade de Hadamard, $\det\mathcal{L}\le\prod_i\lVert b_i\rVert$, com igualdade só para bases ortogonais. Isso motiva a **razão de Hadamard**

$$\mathcal{H}(B)=\Big(\frac{\det\mathcal{L}}{\prod_i\lVert b_i\rVert}\Big)^{1/n}\in(0,1],$$

próxima de 1 para bases boas e de 0 para bases ruins.

## 7.3 Os problemas difíceis

> **Definição 7.3.** O primeiro mínimo $\lambda_1(\mathcal{L})$ é o comprimento do menor vetor não nulo.
> - **SVP** (*shortest vector problem*): encontrar $v\in\mathcal{L}$ com $\lVert v\rVert=\lambda_1$.
> - **CVP** (*closest vector problem*): dado $t\in\mathbb{R}^n$, encontrar $v\in\mathcal{L}$ que minimiza $\lVert t-v\rVert$.
>
> As versões aproximadas, $\mathrm{SVP}_\gamma$ e $\mathrm{CVP}_\gamma$, aceitam respostas até $\gamma$ vezes piores.

> **Teorema 7.4 (Minkowski e heurística gaussiana).** $\lambda_1(\mathcal{L})\le\sqrt{n}\,(\det\mathcal{L})^{1/n}$. Para um reticulado "aleatório", espera-se
>
> $$\lambda_1(\mathcal{L})\approx\sqrt{\frac{n}{2\pi e}}\,(\det\mathcal{L})^{1/n}.$$

Ataques a esquemas de reticulados frequentemente funcionam porque o segredo é um vetor **muito mais curto** do que essa previsão; quanto maior a diferença, mais fácil o ataque.

## 7.4 Babai: CVP com uma base boa

O algoritmo de arredondamento de **Babai** escreve o alvo na base e arredonda as coordenadas:

$$v=B\lfloor B^{-1}t\rceil.$$

Com uma base boa, a região de decisão é "quase um quadrado" e $v$ é de fato próximo de $t$. Com uma base ruim, ela é fina e longa, e $v$ pode estar muito longe. A variante do plano mais próximo usa Gram–Schmidt e tem garantia melhor.

![Figura 7.2](../figuras/fig_7_2_regioes_babai.png)

*Figura 7.2. Regiões de decisão do arredondamento de Babai: cada cor reúne os alvos arredondados para o mesmo ponto. Com a base ruim, o alvo (estrela) é levado a um ponto distante (quadrado).*

> 🔐 **Na criptografia 7.5 — GGH: base boa como chave privada.** O criptossistema GGH (Goldreich, Goldwasser e Halevi, 1997) usa exatamente essa assimetria:
> - **Chave privada:** uma base boa $V$.
> - **Chave pública:** uma base ruim $W=VU$ do mesmo reticulado, com $U$ unimodular.
> - **Cifrar:** $c=Wm+e$, com $e$ pequeno.
> - **Decifrar:** Babai com $V$ encontra $Wm$; então $m=W^{-1}(Wm)$.
>
> O GGH original foi quebrado (Nguyen, 1999) por fraquezas de parâmetros, mas a ideia "base boa = *trapdoor*" sobrevive em esquemas modernos, como as assinaturas Falcon/FN-DSA.

### 💻 Código 7 — [`codigo_07_ggh_babai.py`](../codigos/codigo_07_ggh_babai.py)

```bash
python -m codigos.codigo_07_ggh_babai
# mensagem: [ 3 -7  2]
# base boa  -> [ 3 -7  2] (razão de Hadamard 0.997)
# base ruim -> [  2   0 -15] (razão de Hadamard 0.117)
# det U = 1
```

## 7.5 O algoritmo LLL

O **LLL** (Lenstra, Lenstra e Lovász, 1982) transforma qualquer base numa base razoavelmente boa em tempo polinomial.

> **Definição 7.6 (Base LLL-reduzida).** Com a ortogonalização de Gram–Schmidt $b_i^{\ast},\mu_{ij}$, a base é LLL-reduzida com parâmetro $\delta\in(1/4,1)$ (usualmente $3/4$) se
>
> $$|\mu_{ij}|\le\tfrac12\ \ (j<i)\qquad\text{(redução de tamanho)}$$
> $$\lVert b_k^{\ast}\rVert^2\ge(\delta-\mu_{k,k-1}^2)\lVert b_{k-1}^{\ast}\rVert^2\qquad\text{(condição de Lovász)}.$$

O algoritmo alterna redução de tamanho ($b_k\leftarrow b_k-\lfloor\mu_{kj}\rceil b_j$, uma operação unimodular) e trocas de vetores vizinhos que violam a condição de Lovász. Cada troca diminui uma quantidade inteira positiva por um fator $\le\delta$, o que garante término em tempo polinomial.

> **Teorema 7.7 (Garantia do LLL).** Com $\delta=3/4$, o primeiro vetor de uma base LLL-reduzida satisfaz $\lVert b_1\rVert\le2^{(n-1)/2}\lambda_1(\mathcal{L})$.

O fator exponencial parece ruim, mas na prática o LLL encontra vetores bem mais curtos do que garante, e isso basta para muitos ataques: mochilas de Merkle–Hellman, o método de **Coppersmith** (RSA com expoente pequeno, ROCA) e o **Hidden Number Problem**, que recupera chaves ECDSA a partir de poucos bits vazados dos nonces (como no Minerva). O **BKZ** generaliza o LLL usando SVP exato em blocos de tamanho $\beta$; o custo cresce exponencialmente em $\beta$, e **é esse custo que define a segurança dos parâmetros do ML-KEM**.

### 💻 Código 8 — [`codigo_08_gram_schmidt_lll.py`](../codigos/codigo_08_gram_schmidt_lll.py)

```bash
python -m codigos.codigo_08_gram_schmidt_lll
# base LLL: [[0, -1, 0], [-1, 0, 0], [0, 0, 1]] (9 trocas)
# razão de Hadamard: 0.0013 -> 1.0
```

No exemplo do Código 8, a base "feia" tem determinante $\pm1$: é o próprio $\mathbb{Z}^3$ disfarçado por uma matriz unimodular, e o LLL devolve os vetores canônicos (a menos de sinal), com a razão de Hadamard subindo de 0,0013 para 1.

## ✏️ Exercícios

1. Mostre que $`\begin{pmatrix}1&3\\0&1\end{pmatrix}\begin{pmatrix}1&0\\5&1\end{pmatrix}`$ é unimodular e calcule sua inversa.
2. Para $\mathcal{L}=\mathbb{Z}^2$, desenhe as regiões de Babai para a base $\lbrace(1,0),(3,1)\rbrace$.
3. Calcule a heurística gaussiana para $n=500$ e $\det\mathcal{L}=q^{250}$ com $q=3329$.
4. Execute o **Código 8** com $\delta=0{,}99$ e compare o número de trocas. *(No PDF original, este exercício aponta para o "Código 7", mas o LLL está no Código 8.)*

[Respostas](respostas.md#capítulo-7)
