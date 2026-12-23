# Capítulo 5 · Códigos lineares e criptografia baseada em códigos

[⬅ Capítulo 4](04-algebra-linear-na-criptografia-simetrica.md) · [Índice](../README.md) · [Capítulo 6 ➡](06-produto-interno-e-projecoes.md)

## 5.1 Códigos como subespaços

> **Definição 5.1 (Código linear).** Um código linear $[n,k,d]$ sobre $\mathbb{F}_q$ é um subespaço $\mathcal{C}\subseteq\mathbb{F}_q^n$ de dimensão $k$ cuja distância mínima é $d=\min\lbrace\mathrm{wt}(c): c\in\mathcal{C},\ c\neq0\rbrace$. Uma *matriz geradora* $G\in\mathbb{F}_q^{k\times n}$ tem como linhas uma base de $\mathcal{C}$; uma *matriz de verificação de paridade* $H\in\mathbb{F}_q^{(n-k)\times n}$ satisfaz $\mathcal{C}=\mathrm{Nuc}\,H$.

A mensagem $m\in\mathbb{F}_q^k$ é codificada como $c=mG$ (vetores-linha, como é costume em teoria de códigos), e $GH^\top=0$. Se $G=[I_k\mid P]$, então $H=[-P^\top\mid I_{n-k}]$. A distância mínima é a menor distância entre palavras distintas, porque $d(c,c')=\mathrm{wt}(c-c')$ e $c-c'\in\mathcal{C}$. **Um código com distância $d$ corrige até $t=\lfloor(d-1)/2\rfloor$ erros.**

## 5.2 Síndrome

Se a palavra $c$ chega como $r=c+e$, a síndrome é

$$s=Hr^\top=Hc^\top+He^\top=He^\top.$$

**A síndrome depende só do erro.** Se $e$ tem um único bit em 1, na posição $j$, a síndrome é a $j$-ésima coluna de $H$. No código de Hamming $[7,4,3]$, as 7 colunas de $H$ são os 7 vetores não nulos de $\mathbb{F}_2^3$, então a síndrome identifica a posição de qualquer erro único.

### 💻 Código 6 — [`codigo_06_hamming_sindrome.py`](../codigos/codigo_06_hamming_sindrome.py)

```python
P = np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1]])
G = np.hstack([np.eye(4, dtype=int), P])          # G = [I | P]
H = np.hstack([P.T, np.eye(3, dtype=int)])        # H = [P^T | I]
```

```bash
python -m codigos.codigo_06_hamming_sindrome
# [1 0 1 1 0 1 0] [0 1 1] 2 True
# dois erros: síndrome [1 0 0] aponta a posição 4 -> bits errados depois da 'correção': 3
```

A segunda linha é o Exercício 5.2: com dois erros, a síndrome aponta uma terceira posição e a "correção" piora a palavra.

## 5.3 Limitante de Singleton e códigos MDS

> **Teorema 5.2 (Singleton).** Todo código $[n,k,d]$ satisfaz $d\le n-k+1$. Códigos que atingem a igualdade são chamados **MDS** (*maximum distance separable*).

*Prova.* Apague as primeiras $d-1$ coordenadas de todas as palavras. Palavras distintas continuam distintas (diferiam em pelo menos $d$ posições), então $q^k\le q^{\,n-d+1}$. $\square$

> 🔐 **Na criptografia 5.3 — a MixColumns é um código MDS.** O código gerado por $[I_4\mid M^\top]$, com $M$ a matriz da MixColumns, tem palavras $(x,Mx)$ de comprimento 8 e dimensão 4. Seu peso mínimo é exatamente o número de ramificação $\mathcal{B}(M)$. Como $\mathcal{B}(M)=5=8-4+1$, o código é MDS. **Projetar camadas de difusão é, literalmente, procurar códigos MDS com matrizes baratas de multiplicar.**

## 5.4 Decodificar é difícil: McEliece, Niederreiter e HQC

> **Teorema 5.4 (Decodificação por síndrome é NP-difícil).** Dados $H$, $s$ e $t$, decidir se existe $e$ com $\mathrm{wt}(e)\le t$ e $He^\top=s$ é NP-completo para códigos lineares gerais (Berlekamp, McEliece e van Tilborg, 1978).

Para certos códigos estruturados, como os de **Goppa**, existe um decodificador eficiente. O criptossistema de **McEliece** (1978) esconde essa estrutura:

- **Chave privada:** um código de Goppa com geradora $G$ e decodificador eficiente, uma matriz invertível $S$ e uma permutação $P$.
- **Chave pública:** $G'=SGP$, que parece a geradora de um código aleatório.
- **Cifrar:** $c=mG'+e$, com $\mathrm{wt}(e)=t$ aleatório.
- **Decifrar:** $cP^{-1}=(mS)G+eP^{-1}$; decodificar remove o erro (de mesmo peso) e devolve $mS$; multiplicar por $S^{-1}$.

A variante de **Niederreiter** publica uma matriz de paridade e cifra o próprio erro como síndrome; o *Classic McEliece* segue essa linha. O **HQC**, selecionado pelo NIST em 2025, usa códigos quase cíclicos, em que as matrizes são formadas por blocos circulantes, e um bloco circulante $n\times n$ é a matriz de multiplicação por um polinômio em $\mathbb{F}_2[x]/(x^n-1)$. É a mesma ideia estrutural dos reticulados ideais do [Capítulo 8](08-lwe-e-ml-kem.md), com $x^n-1$ no lugar de $x^n+1$.

### O ataque genérico: decodificação por conjunto de informação

O ataque de **Prange** (1962) é um uso engenhoso de eliminação gaussiana. Escolha ao acaso $k$ colunas de $G'$ e torça para o erro ser zero nessas posições. Se a submatriz for invertível, a eliminação recupera $m$ a partir dessas $k$ coordenadas, e basta verificar se $mG'$ fica a distância $t$ de $c$. A probabilidade de sucesso por tentativa é

$$\Pr[\text{erro evita as }k\text{ colunas}]=\binom{n-t}{k}\Big/\binom{n}{k},$$

que decai exponencialmente em $t$. Refinamentos (Stern, Dumer, BJMM) melhoram o expoente, e os parâmetros do Classic McEliece são escolhidos contra eles. A função `log2_prange` do Código 6 calcula esse custo.

## ✏️ Exercícios

1. Escreva $G$ e $H$ do código de repetição $[3,1,3]$ sobre $\mathbb{F}_2$. Quantos erros ele corrige?
2. No Código 6, troque dois bits de $c$. O que a síndrome indica? Por que o código de Hamming falha nesse caso?
3. Mostre que um código MDS $[n,k]$ tem qualquer conjunto de $k$ colunas da geradora linearmente independente.
4. Para $n=3488$, $k=2720$ e $t=64$ (parâmetros da ordem do Classic McEliece), estime $\log_2$ do inverso da probabilidade de Prange.

[Respostas](respostas.md#capítulo-5)
