# Capítulo 9 · Autovalores, decomposição espectral e SVD

[⬅ Capítulo 8](08-lwe-e-ml-kem.md) · [Índice](../README.md) · [Capítulo 10 ➡](10-computacao-quantica.md)

## 9.1 Autovalores e autovetores

> **Definição 9.1.** $\lambda$ é *autovalor* de $A\in K^{n\times n}$ se existe $v\neq0$ com $Av=\lambda v$; $v$ é um *autovetor*. Os autovalores são as raízes do polinômio característico $p_A(\lambda)=\det(A-\lambda I)$.

Se $A$ tem $n$ autovetores independentes, colocados nas colunas de $P$, então $A=PDP^{-1}$ com $D$ diagonal, e potências ficam triviais: $A^k=PD^kP^{-1}$. Na [Figura 2.1](02-matrizes-e-transformacoes.md), $`A=\begin{pmatrix}2&1\\1&2\end{pmatrix}`$ tem autovetores $(1,1)$ e $(1,-1)$, com autovalores 3 e 1.

> 🔐 **Na criptografia 9.2 — o período de um LFSR é a ordem de uma matriz.** O estado do LFSR evolui por $x_t=C^tx_0$ ([Capítulo 4](04-algebra-linear-na-criptografia-simetrica.md)). O período é o menor $t$ com $C^t=I$, a ordem de $C$ no grupo das matrizes invertíveis. Os autovalores de $C$ vivem numa extensão $\mathbb{F}_{2^L}$: são as raízes do polinômio de realimentação. Se ele é primitivo, essas raízes têm ordem $2^L-1$, e esse é o período. A NTT do capítulo anterior é outro exemplo de diagonalização sobre um corpo finito.

## 9.2 Matrizes simétricas: o teorema espectral

> **Teorema 9.3 (Teorema espectral).** Se $A\in\mathbb{R}^{n\times n}$ é simétrica, existem $Q$ ortogonal ($Q^\top Q=I$) e $\Lambda$ diagonal real com $A=Q\Lambda Q^\top=\sum_i\lambda_iq_iq_i^\top$.

Matrizes de covariância e matrizes $A^\top A$ são simétricas e semidefinidas positivas ($\lambda_i\ge0$). O quociente de Rayleigh $x^\top Ax/x^\top x$ atinge o máximo $\lambda_{\max}$ no autovetor correspondente, que é a **direção de maior variância** na PCA ([Capítulo 11](11-redes-neurais-e-anomalias.md)).

## 9.3 Decomposição em valores singulares

> **Teorema 9.4 (SVD).** Toda $A\in\mathbb{R}^{m\times n}$ se escreve como $A=U\Sigma V^\top$, com $U$ e $V$ ortogonais e $\Sigma$ diagonal com $\sigma_1\ge\sigma_2\ge\dots\ge0$, os *valores singulares*.

Geometricamente, $A$ leva a esfera unitária numa elipsoide: $V$ escolhe as direções de entrada, $\Sigma$ estica cada uma por $\sigma_i$ e $U$ gira o resultado. Os $\sigma_i^2$ são os autovalores de $A^\top A$.

![Figura 9.1](../figuras/fig_9_1_svd.png)

*Figura 9.1. A SVD como geometria: os vetores singulares à direita $v_i$ são levados nos semi-eixos $\sigma_iu_i$ da elipse.*

Três consequências usadas adiante:

1. **Norma espectral:** $\lVert A\rVert_2=\max_{x\ne0}\lVert Ax\rVert/\lVert x\rVert=\sigma_1$. Ela limita o quanto uma camada de rede neural pode amplificar uma perturbação ([Capítulo 12](12-ataques-adversariais.md)).
2. **Melhor aproximação de posto $k$ (Eckart–Young):** $A_k=\sum_{i\le k}\sigma_iu_iv_i^\top$ minimiza $\lVert A-B\rVert$ entre as matrizes de posto $\le k$. É a matemática da PCA.
3. **Número de condição:** $\kappa(A)=\sigma_1/\sigma_n$ mede o quanto resolver $Ax=b$ amplifica erros nos dados. **Uma base de reticulado ruim é, tipicamente, muito mal condicionada** (veja o Exercício 9.4).

## 9.4 Matrizes unitárias

Sobre $\mathbb{C}$, a transposta vira a adjunta $A^\dagger=\overline{A}^\top$. Uma matriz é *unitária* se $U^\dagger U=I$. Ela preserva normas, $\lVert Ux\rVert=\lVert x\rVert$, e todos os seus autovalores têm módulo 1, ou seja, são da forma $e^{i\theta}$. **Toda operação de um computador quântico, exceto a medição, é uma matriz unitária**, e o algoritmo de Shor consiste em estimar um desses ângulos $\theta$.

## 💻 No código

- `numero_de_condicao` no [Código 8](../codigos/codigo_08_gram_schmidt_lll.py) calcula $\kappa$ pela SVD.
- `periodo` no [Código 3](../codigos/codigo_03_lfsr.py) acha a ordem da matriz companheira.
- O teste `test_fibonacci_por_diagonalizacao` confere a fórmula de Binet do Exercício 9.1.

## ✏️ Exercícios

1. Diagonalize $`\begin{pmatrix}1&1\\1&0\end{pmatrix}`$ (a matriz de Fibonacci) e deduza a fórmula de Binet para $F_k$.
2. Mostre que os valores singulares de uma matriz ortogonal são todos 1.
3. Mostre que, se $U$ é unitária e $Uv=\lambda v$, então $|\lambda|=1$.
4. Calcule $\kappa$ para a base boa e para a base ruim do **Código 7**. *(No PDF original, este exercício cita o "Código 8", mas a resposta, $\kappa\approx1{,}3$ e $\approx1877$, corresponde às bases $V$ e $W$ do Código 7.)*

[Respostas](respostas.md#capítulo-9)
