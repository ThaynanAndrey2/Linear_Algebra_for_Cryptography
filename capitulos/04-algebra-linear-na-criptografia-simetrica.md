# Capítulo 4 · Álgebra linear na criptografia simétrica

[⬅ Capítulo 3](03-sistemas-lineares-e-eliminacao.md) · [Índice](../README.md) · [Capítulo 5 ➡](05-codigos-lineares.md)

Cifras simétricas modernas misturam **partes lineares** (que espalham a informação rapidamente) com **partes não lineares** (que impedem a álgebra do capítulo anterior). Este capítulo mostra as duas faces: como a parte linear é descrita por matrizes e como a parte não linear é medida por aproximações lineares.

## 4.1 LFSR: um registrador que é uma matriz

Um registrador de deslocamento com realimentação linear (LFSR) de comprimento $L$ gera bits pela recorrência

$$s_{t+L}=c_0s_t+c_1s_{t+1}+\dots+c_{L-1}s_{t+L-1}\pmod 2.$$

Com o estado $x_t=(s_t,\dots,s_{t+L-1})^\top$, a recorrência é $x_{t+1}=Cx_t$, e portanto $x_t=C^tx_0$, onde $C$ é a **matriz companheira**:

```math
C=\begin{pmatrix}0&1&0&\cdots&0\\0&0&1&\cdots&0\\\vdots&&&\ddots&\vdots\\0&0&0&\cdots&1\\c_0&c_1&c_2&\cdots&c_{L-1}\end{pmatrix}
```

Se o polinômio de realimentação é **primitivo** sobre $\mathbb{F}_2$, a sequência tem período máximo $2^L-1$. Estatisticamente a saída parece aleatória. Algebricamente, é transparente:

> **Teorema 4.1 ($2L$ bits revelam o LFSR).** Conhecidos $2L$ bits consecutivos $s_0,\dots,s_{2L-1}$, os coeficientes satisfazem o sistema linear com a matriz de **Hankel**
>
> ```math
> \begin{pmatrix}s_0&s_1&\cdots&s_{L-1}\\s_1&s_2&\cdots&s_L\\\vdots&&&\vdots\\s_{L-1}&s_L&\cdots&s_{2L-2}\end{pmatrix}\begin{pmatrix}c_0\\\vdots\\c_{L-1}\end{pmatrix}=\begin{pmatrix}s_L\\\vdots\\s_{2L-1}\end{pmatrix}
> ```
>
> Se a matriz é invertível, a solução é única.

Quando $L$ é desconhecido, o algoritmo de **Berlekamp–Massey** encontra o menor LFSR que gera a sequência em $O(n^2)$; esse menor $L$ é a *complexidade linear*. Uma boa sequência pseudoaleatória precisa de complexidade linear perto de $n/2$, e por isso LFSRs nunca são usados sozinhos.

### 💻 Código 3 — [`codigo_03_lfsr.py`](../codigos/codigo_03_lfsr.py)

```bash
python -m codigos.codigo_03_lfsr
# taps recuperados com 2L = 10 bits: [1, 0, 0, 1, 0]
# período: 31
```

## 4.2 O AES por dentro: duas matrizes

### A S-box: inverso em $\mathrm{GF}(2^8)$ seguido de uma transformação afim

A S-box do AES é $S(x)=A\,x^{-1}+c$, onde $x^{-1}$ é o inverso em $\mathrm{GF}(2^8)$ (com $0^{-1}:=0$) visto como vetor de $\mathbb{F}_2^8$, $c$ é o byte `63` e $A$ é a matriz circulante cuja linha $i$ tem 1s nas colunas $i,i+4,i+5,i+6,i+7\pmod 8$. **Toda a não linearidade vem da inversão**; a matriz $A$ existe para destruir a estrutura algébrica simples de $x\mapsto x^{-1}$ (que tem pontos fixos 0 e 1, por exemplo).

### MixColumns: uma matriz sobre $\mathrm{GF}(2^8)$

Cada coluna de 4 bytes do estado é multiplicada, em $\mathrm{GF}(2^8)$, por

```math
M=\begin{pmatrix}02&03&01&01\\01&02&03&01\\01&01&02&03\\03&01&01&02\end{pmatrix},\qquad
M^{-1}=\begin{pmatrix}0E&0B&0D&09\\09&0E&0B&0D\\0D&09&0E&0B\\0B&0D&09&0E\end{pmatrix}.
```

> **Definição 4.2 (Número de ramificação).** $\mathcal{B}(M)=\min_{x\neq0}\big(\mathrm{wt}(x)+\mathrm{wt}(Mx)\big)$, com o peso contado em bytes não nulos.

Para uma matriz $4\times4$ o máximo possível é $\mathcal{B}=5$, e a matriz do AES atinge esse valor: se uma diferença (ou máscara) atravessa a MixColumns, **pelo menos 5 bytes** ficam ativos entre entrada e saída.

> **Teorema 4.3 (Estratégia da trilha larga, Daemen–Rijmen).** No AES, qualquer trilha diferencial ou linear de 4 rodadas tem pelo menos $\mathcal{B}^2=25$ S-boxes ativas.

Combinado com as propriedades da S-box calculadas abaixo (probabilidade diferencial máxima $2^{-6}$ e correlação máxima $2^{-3}$), isso limita qualquer trilha diferencial de 4 rodadas a $(2^{-6})^{25}=2^{-150}$ e qualquer trilha linear a correlação $(2^{-3})^{25}=2^{-75}$. **É esse argumento, puramente de álgebra linear, que dá confiança no AES contra as criptoanálises linear e diferencial.**

### 💻 Código 4 — [`codigo_04_aes_matrizes.py`](../codigos/codigo_04_aes_matrizes.py)

Constrói a S-box pela matriz afim, confere $MM^{-1}=I$ e calcula o número de ramificação:

```bash
python -m codigos.codigo_04_aes_matrizes
# S(0x00) = 0x63  S(0x53) = 0xed
# MC · MC^{-1} = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
# número de ramificação da MixColumns: 5
```

## 4.3 Criptoanálise linear e a transformada de Walsh

> **Definição 4.4.** Para $S:\mathbb{F}_2^n\to\mathbb{F}_2^m$ e máscaras $a,b$, seja $p=\Pr_x[a\cdot x=b\cdot S(x)]$. O *viés* é $\varepsilon=p-\tfrac12$ e a *correlação* é $c=2\varepsilon$. A tabela de aproximações lineares é
>
> $$\mathrm{LAT}(a,b)=\left|\lbrace x: a\cdot x=b\cdot S(x)\rbrace\right|-2^{n-1}=2^n\varepsilon.$$

Calcular a LAT diretamente custa $2^{2n}$ por máscara de saída. A ferramenta certa é uma transformação linear, a **transformada de Walsh–Hadamard**:

```math
W_f(a)=\sum_{x\in\mathbb{F}_2^n}(-1)^{f(x)+a\cdot x}=(H_nF)_a,\qquad H_n=\underbrace{\begin{pmatrix}1&1\\1&-1\end{pmatrix}\otimes\cdots\otimes\begin{pmatrix}1&1\\1&-1\end{pmatrix}}_{n\text{ vezes}},
```

onde $F=((-1)^{f(x)})_x$. Como $H_n$ é produto de Kronecker de matrizes $2\times2$, multiplicá-la por um vetor custa $O(n2^n)$, como na FFT. Basta notar que $\mathrm{LAT}(a,b)=\tfrac12W_{b\cdot S}(a)$.

### 💻 Código 5 — [`codigo_05_walsh_lat_ddt.py`](../codigos/codigo_05_walsh_lat_ddt.py)

```bash
python -m codigos.codigo_05_walsh_lat_ddt
# max |LAT| = 16 -> viés 2^-4, correlação 2^-3
# max DDT = 4 -> probabilidade diferencial 2^-6
```

![Figura 4.1](../figuras/fig_4_1_lat_aes.png)

*Figura 4.1. A LAT da S-box do AES. À esquerda, $|\mathrm{LAT}(a,b)|$ para todas as $2^{16}$ máscaras. À direita, a distribuição: nenhum valor passa de 16, logo $|\varepsilon|\le2^{-4}$ e $|c|\le2^{-3}$.*

A mesma matriz $H_n$ reaparece no [Capítulo 10](10-computacao-quantica.md) como a porta de Hadamard aplicada a $n$ qubits, a menos do fator $2^{-n/2}$ que a torna unitária.

### O lema do empilhamento

Uma cifra tem várias rodadas; aproximações das rodadas se combinam somando as paridades. Se $X_1,\dots,X_k$ são bits independentes com vieses $\varepsilon_i$,

$$\Pr[X_1\oplus\dots\oplus X_k=0]-\tfrac12=2^{k-1}\prod_{i=1}^k\varepsilon_i,\qquad\text{equivalentemente}\qquad c=\prod_i c_i.$$

**Correlações se multiplicam.** Um ataque linear (Matsui, 1993) com correlação $c$ precisa de cerca de $1/c^2$ pares de texto claro e cifrado. Para o AES, com $|c|\le2^{-75}$ em 4 rodadas, isso já ultrapassa os $2^{128}$ textos que existem.

> **Exemplo 4.5.** Três aproximações com $\varepsilon=2^{-4}$ dão $\varepsilon_{\text{total}}=2^2\cdot2^{-12}=2^{-10}$ (correlação $2^{-9}$), e o ataque precisaria de cerca de $2^{18}$ pares.

## ✏️ Exercícios

1. Mostre que, para uma função afim $S(x)=Ax+c$, cada linha $b$ da LAT tem um único $a$ com $|\mathrm{LAT}(a,b)|=2^{n-1}$. Qual?
2. Prove o lema do empilhamento para $k=2$.
3. Calcule $H_2$ explicitamente e verifique que $H_n^2=2^nI$.
4. Use o Código 3 para verificar que o LFSR com $c=(1,0,0,1,0)$ tem período 31.

[Respostas](respostas.md#capítulo-4)
