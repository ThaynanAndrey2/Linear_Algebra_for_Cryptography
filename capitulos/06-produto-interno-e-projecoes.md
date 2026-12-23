# Capítulo 6 · Produto interno, ortogonalidade e projeções

[⬅ Capítulo 5](05-codigos-lineares.md) · [Índice](../README.md) · [Capítulo 7 ➡](07-reticulados.md)

A partir daqui voltamos a $\mathbb{R}^n$, onde existe **geometria**: comprimentos, ângulos e distâncias euclidianas. Ela é indispensável para reticulados, mínimos quadrados, PCA e exemplos adversariais.

## 6.1 Produto interno e normas

O produto interno usual é $\langle x,y\rangle=x^\top y=\sum_ix_iy_i$, que induz a norma euclidiana $\lVert x\rVert_2=\sqrt{\langle x,x\rangle}$. Outras normas aparecem com frequência:

$$\lVert x\rVert_1=\sum_i|x_i|,\qquad \lVert x\rVert_\infty=\max_i|x_i|,\qquad \lVert x\rVert_p=\Big(\sum_i|x_i|^p\Big)^{1/p}.$$

> **Teorema 6.1 (Cauchy–Schwarz e Hölder).** $|\langle x,y\rangle|\le\lVert x\rVert_2\lVert y\rVert_2$. Mais geralmente, se $1/p+1/q=1$, então $|\langle x,y\rangle|\le\lVert x\rVert_p\lVert y\rVert_q$. Em particular,
>
> $$\max_{\lVert\eta\rVert_\infty\le\varepsilon}\langle w,\eta\rangle=\varepsilon\lVert w\rVert_1,\qquad\text{atingido em }\eta=\varepsilon\,\mathrm{sign}(w).$$

Essa igualdade é **toda a matemática por trás do ataque FGSM** do [Capítulo 12](12-ataques-adversariais.md).

## 6.2 Bases ortogonais e Gram–Schmidt

Uma base é ortonormal se $\langle q_i,q_j\rangle=\delta_{ij}$; nela, as coordenadas saem de graça: $x=\sum_i\langle x,q_i\rangle q_i$. O processo de **Gram–Schmidt** transforma qualquer base $b_1,\dots,b_n$ numa base ortogonal $b_1^{\ast},\dots,b_n^{\ast}$:

$$b_i^{\ast}=b_i-\sum_{j<i}\mu_{ij}b_j^{\ast},\qquad \mu_{ij}=\frac{\langle b_i,b_j^{\ast}\rangle}{\langle b_j^{\ast},b_j^{\ast}\rangle}.$$

Cada $b_i^{\ast}$ é a componente de $b_i$ ortogonal aos anteriores. Em forma matricial, $B=B^{\ast}U$ com $U$ triangular superior unitária; normalizando, obtém-se a decomposição $QR$. Como $\det U=1$,

$$|\det B|=\prod_{i=1}^n\lVert b_i^{\ast}\rVert.$$

Essa identidade é a base da análise do algoritmo **LLL** ([Capítulo 7](07-reticulados.md)). A função `gram_schmidt` do [Código 8](../codigos/codigo_08_gram_schmidt_lll.py) a implementa com frações exatas.

## 6.3 Projeções e mínimos quadrados

A projeção ortogonal de $b$ sobre o espaço coluna de $A$ (colunas independentes) é

$$p=A(A^\top A)^{-1}A^\top b=Pb,\qquad P^2=P,\qquad P^\top=P,$$

e o resíduo $b-p$ é ortogonal a todas as colunas de $A$. Se $Ax=b$ não tem solução (mais equações que incógnitas, com ruído), a solução de **mínimos quadrados** minimiza $\lVert Ax-b\rVert_2$ e satisfaz as **equações normais**

$$A^\top A\hat{x}=A^\top b.$$

![Figura 6.1](../figuras/fig_6_1_projecao_minimos_quadrados.png)

*Figura 6.1. À esquerda, a projeção de $b$ sobre a reta gerada por $a$: o resíduo é perpendicular. À direita, mínimos quadrados: a reta minimiza a soma dos quadrados dos segmentos laranja.*

> 🔐 **Na criptografia 6.2 — por que o LWE não é mínimos quadrados.** O problema LWE do [Capítulo 8](08-lwe-e-ml-kem.md) parece regressão: $b=As+e$ com ruído pequeno. Sobre $\mathbb{R}$, mínimos quadrados resolveria. A diferença é a **redução módulo $q$**: ela "enrola" $\mathbb{R}$ num círculo, destrói a noção de "pequeno" após cada soma e torna as equações normais inúteis. É exatamente a combinação de **linearidade, ruído e aritmética modular** que cria a dificuldade.

## ✏️ Exercícios

1. Aplique Gram–Schmidt a $b_1=(3,1)$, $b_2=(2,2)$ e verifique $|\det B|=\prod\lVert b_i^{\ast}\rVert$.
2. Mostre que $P=A(A^\top A)^{-1}A^\top$ satisfaz $P^2=P$ e que $I-P$ projeta no complemento ortogonal.
3. Encontre $\eta$ com $\lVert\eta\rVert_2\le\varepsilon$ que maximiza $\langle w,\eta\rangle$. Compare $\varepsilon\lVert w\rVert_2$ com $\varepsilon\lVert w\rVert_1$ para $w=(1,\dots,1)\in\mathbb{R}^d$.

[Respostas](respostas.md#capítulo-6)
