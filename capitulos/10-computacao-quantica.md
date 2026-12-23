# Capítulo 10 · A álgebra linear da computação quântica

[⬅ Capítulo 9](09-autovalores-e-svd.md) · [Índice](../README.md) · [Capítulo 11 ➡](11-redes-neurais-e-anomalias.md)

Um computador quântico é, matematicamente, uma **máquina de multiplicar vetores enormes por matrizes unitárias**. Este capítulo traduz o algoritmo de Shor para a linguagem de vetores e matrizes.

## 10.1 Estados, produto tensorial e medição

O estado de $n$ qubits é um vetor unitário $|\psi\rangle\in\mathbb{C}^{2^n}$, com a base canônica indexada por cadeias de bits: $|\psi\rangle=\sum_{x\in\lbrace0,1\rbrace^n}\alpha_x|x\rangle$, $\sum|\alpha_x|^2=1$. Medir na base canônica produz $x$ com probabilidade $|\alpha_x|^2$. Sistemas se combinam pelo **produto tensorial** (de Kronecker):

```math
\begin{pmatrix}a\\b\end{pmatrix}\otimes\begin{pmatrix}c\\d\end{pmatrix}=\begin{pmatrix}ac\\ad\\bc\\bd\end{pmatrix},\qquad \dim(\mathbb{C}^2)^{\otimes n}=2^n.
```

É esse crescimento exponencial da dimensão que torna a simulação clássica cara.

## 10.2 Portas são matrizes unitárias

A porta de Hadamard e sua versão em $n$ qubits são

```math
H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad H^{\otimes n}|0\cdots0\rangle=\frac{1}{\sqrt{2^n}}\sum_x|x\rangle.
```

$H^{\otimes n}$ é a matriz de Walsh–Hadamard do [Capítulo 4](04-algebra-linear-na-criptografia-simetrica.md), normalizada: **a mesma transformação que calcula a LAT do AES cria a superposição uniforme do algoritmo de Shor.**

## 10.3 A transformada de Fourier quântica

> **Definição 10.1 (QFT).** Com $N=2^n$ e $\omega=e^{2\pi i/N}$, a QFT é a matriz unitária $F_N=\frac{1}{\sqrt N}\big(\omega^{jk}\big)_{j,k=0}^{N-1}$.

> **Teorema 10.2 (A QFT revela períodos).** Seja $|\psi\rangle=\frac{1}{\sqrt M}\sum_{k=0}^{M-1}|x_0+kr\rangle$ um estado periódico com período $r$ dividindo $N$, $M=N/r$. Então $F_N|\psi\rangle$ tem amplitude não nula **só nos múltiplos de $N/r$**, cada um com probabilidade $1/r$.

*Prova.* A amplitude em $y$ é

$$\frac{1}{\sqrt{NM}}\sum_{k=0}^{M-1}\omega^{(x_0+kr)y}=\frac{\omega^{x_0y}}{\sqrt{NM}}\sum_{k=0}^{M-1}\big(e^{2\pi i\ ry/N}\big)^k.$$

A soma geométrica vale $M$ se $ry/N\in\mathbb{Z}$, isto é, se $y$ é múltiplo de $N/r$, e 0 caso contrário. A probabilidade de cada um dos $r$ múltiplos é $M^2/(NM)=1/r$. $\square$

Se $r$ não divide $N$, a soma não se anula exatamente, mas se concentra perto dos múltiplos de $N/r$, e **frações contínuas** recuperam $r$.

![Figura 10.1](../figuras/fig_10_1_qft.png)

*Figura 10.1. À esquerda, as fases da matriz da QFT para $N=16$: cada linha gira com uma frequência diferente. À direita, a QFT de um estado de período 4 concentra toda a probabilidade em 0, 4, 8, 12.*

### 💻 Código 11 — [`codigo_11_qft_shor_grover.py`](../codigos/codigo_11_qft_shor_grover.py)

```bash
python -m codigos.codigo_11_qft_shor_grover
# QFT unitária: True
# picos da QFT de um estado de período 4: [ 0  4  8 12]
# órbita de 1 sob ×7 mod 15: [1, 7, 4, 13]
# autovalores de U_7: [-1.+0.j  0.+1.j  0.-1.j  1.+0.j]
# Grover em N = 1024: 25 iterações, P[sucesso] = 0.9995
```

## 10.4 O operador de Shor e seus autovetores

O algoritmo de Shor usa $U_a|y\rangle=|ay\bmod N\rangle$, uma **matriz de permutação** (logo unitária). Restrita à órbita $\lbrace1,a,a^2,\dots,a^{r-1}\rbrace$, onde $r$ é a ordem de $a$, ela é uma permutação cíclica de tamanho $r$, com autovetores e autovalores

$$|u_s\rangle=\frac{1}{\sqrt r}\sum_{k=0}^{r-1}e^{-2\pi isk/r}|a^k\bmod N\rangle,\qquad U_a|u_s\rangle=e^{2\pi is/r}|u_s\rangle,\qquad s=0,\dots,r-1.$$

Os autovetores de uma permutação cíclica são as colunas de uma matriz de Fourier. E vale

$$\frac{1}{\sqrt r}\sum_{s=0}^{r-1}|u_s\rangle=|1\rangle,$$

então o estado $|1\rangle$, fácil de preparar, **já é uma superposição de todos os autovetores**. A estimativa de fase aplica potências controladas $U_a^{2^j}$ e uma QFT inversa e devolve uma aproximação de $s/r$ para um $s$ aleatório. **Todo o algoritmo é estimar um autovalor de uma matriz de permutação; o resto é teoria dos números.** O Código 11 confere as duas identidades acima para $a=7$, $N=15$.

## 10.5 Grover como rotação num plano

O algoritmo de Grover procura um elemento marcado entre $N$. Seja $|w\rangle$ o estado marcado e $|s\rangle$ a superposição uniforme, com $\langle w,s\rangle=1/\sqrt N=\sin\theta$. Cada iteração aplica duas reflexões,

$$G=(2|s\rangle\langle s|-I)(I-2|w\rangle\langle w|),$$

e **a composição de duas reflexões é uma rotação** de ângulo $2\theta$ no plano gerado por $|w\rangle$ e $|s\rangle$. Partindo de um ângulo $\theta$, são necessárias cerca de $\frac{\pi/2}{2\theta}\approx\frac{\pi}{4}\sqrt N$ rotações para chegar perto de $|w\rangle$. É daí que vem o ganho quadrático do Grover, que reduz a segurança de uma chave de $k$ bits para cerca de $k/2$ bits, e por que o **AES-256** é a escolha conservadora.

## ✏️ Exercícios

1. Calcule $H\otimes H$ explicitamente e compare com $H_2$ do Capítulo 4.
2. Verifique que $F_4$ é unitária e calcule $F_4^2$. Que operação ela representa?
3. Para $a=7$ e $N=15$, escreva $|u_1\rangle$ e verifique $U_7|u_1\rangle=i|u_1\rangle$.
4. Para $N=2^{128}$, quantas iterações de Grover são necessárias? Compare com a busca exaustiva.

[Respostas](respostas.md#capítulo-10)
