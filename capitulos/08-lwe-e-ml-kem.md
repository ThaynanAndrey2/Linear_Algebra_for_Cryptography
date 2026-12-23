# Capítulo 8 · LWE e a álgebra do ML-KEM

[⬅ Capítulo 7](07-reticulados.md) · [Índice](../README.md) · [Capítulo 9 ➡](09-autovalores-e-svd.md)

## 8.1 Learning With Errors

> **Definição 8.1 (LWE).** Fixe $n$, um módulo $q$ e uma distribuição $\chi$ de "erros pequenos" em $\mathbb{Z}_q$. Para um segredo $s\in\mathbb{Z}_q^n$, uma amostra LWE é $(a,b)$ com $a$ uniforme e $b=\langle a,s\rangle+e\bmod q$, $e\leftarrow\chi$. Empilhando $m$ amostras:
>
> $$b=As+e\pmod q,\qquad A\in\mathbb{Z}_q^{m\times n}.$$
>
> O problema de *busca* é recuperar $s$; o de *decisão* é distinguir $(A,b)$ de $(A,u)$ com $u$ uniforme.

**Sem o erro**, isso é um sistema linear sobre $\mathbb{Z}_q$, e $n$ equações independentes bastam para resolvê-lo por eliminação gaussiana. **Com o erro**, a eliminação amplifica o ruído: cada combinação de linhas soma erros, e depois da eliminação o "erro" resultante é uniforme.

### 💻 Código 9 — [`codigo_09_lwe_gauss.py`](../codigos/codigo_09_lwe_gauss.py)

```bash
python -m codigos.codigo_09_lwe_gauss
# sem erro, Gauss recupera s: True
# com erro, Gauss recupera s: False | resíduo máximo do chute: 41 (o verdadeiro s deixa resíduo 2 )
# Regev decifra 200 bits: True
```

Com $q=97$, o chute da eliminação deixa resíduos de até 41 (praticamente uniformes em $(-48,48]$), enquanto o segredo verdadeiro deixa resíduos de no máximo 2.

> **Teorema 8.2 (Regev, 2005, informal).** Para parâmetros adequados (erro gaussiano de largura $\alpha q>2\sqrt{n}$), resolver LWE **em média** é pelo menos tão difícil quanto resolver versões aproximadas de SVP **no pior caso**, por meio de uma redução quântica.

## 8.2 O LWE como problema de reticulado

O conjunto $\Lambda_q(A)=\lbrace y\in\mathbb{Z}^m: y\equiv Az\pmod q\text{ para algum }z\rbrace$ é um reticulado. Como $b$ difere de $As\in\Lambda_q(A)$ por $e$ pequeno, recuperar $s$ é uma instância de **CVP** com alvo $b$. O *ataque primal* acrescenta $b$ à base e procura um vetor excepcionalmente curto, $(e,1)$, com BKZ. A segurança concreta do ML-KEM é estimada pelo custo desse BKZ.

## 8.3 Cifra de Regev e por que ela funciona

- **Chave pública:** $(A,\ b=As+e)$. **Privada:** $s$.
- **Cifrar um bit $\mu$:** sorteie $r\in\lbrace0,1\rbrace^m$ e envie $u^\top=r^\top A$, $v=r^\top b+\mu\lfloor q/2\rfloor$.
- **Decifrar:** calcule $v-u^\top s=r^\top e+\mu\lfloor q/2\rfloor$ e decida pelo mais próximo: $0$ ou $q/2$.

A decifração está correta enquanto $|r^\top e|<q/4$. Com $m=64$ erros em $\lbrace-2,\dots,2\rbrace$, $|r^\top e|\le128\ll q/4$. A classe `Regev` do Código 9 implementa o esquema.

![Figura 8.1](../figuras/fig_8_1_regev.png)

*Figura 8.1. Decifração da cifra de Regev com $q=3329$. À esquerda, os valores $v-\langle u,s\rangle$ no círculo $\mathbb{Z}_q$: bits 0 perto de 0 e bits 1 perto de $q/2$. À direita, o erro acumulado, sempre muito menor que $q/4$.*

## 8.4 Estrutura: anéis de polinômios como matrizes

Uma matriz $A$ aleatória $m\times n$ tem $mn$ entradas, o que torna as chaves enormes. A solução é usar **matrizes estruturadas**. No anel

$$R_q=\mathbb{Z}_q[x]/(x^n+1),$$

multiplicar por um polinômio fixo $a(x)$ é uma transformação linear de $\mathbb{Z}_q^n$, cuja matriz é **negacíclica**:

```math
M_a=\begin{pmatrix}a_0&-a_{n-1}&\cdots&-a_1\\a_1&a_0&\cdots&-a_2\\\vdots&&\ddots&\vdots\\a_{n-1}&a_{n-2}&\cdots&a_0\end{pmatrix}
```

A coluna $j$ é $x^ja(x)$; como $x^n=-1$, o que "passa do fim" volta com sinal trocado. Uma matriz $n\times n$ fica descrita por $n$ números.

- **Ring-LWE:** $b(x)=a(x)s(x)+e(x)$ em $R_q$, ou seja, LWE com $A=M_a$.
- **Module-LWE:** $b=As+e$ com $A\in R_q^{k\times k}$, uma matriz $kn\times kn$ formada por blocos negacíclicos. O **ML-KEM (FIPS 203)** usa $n=256$, $q=3329$ e $k=2,3,4$ para os três níveis de segurança.

## 8.5 A NTT diagonaliza a multiplicação

Se $\zeta$ é uma raiz primitiva $2n$-ésima da unidade em $\mathbb{Z}_q$ (o que exige $2n\mid q-1$), então $x^n+1=\prod_{i=0}^{n-1}(x-\zeta^{2i+1})$. Pelo Teorema Chinês do Resto para polinômios, $R_q\cong\mathbb{Z}_q^n$, levando $a(x)$ às avaliações $a(\zeta^{2i+1})$. Em linguagem de matrizes, com a Vandermonde $T_{ij}=(\zeta^{2i+1})^j$:

$$TM_aT^{-1}=\mathrm{diag}\big(a(\zeta),a(\zeta^3),\dots,a(\zeta^{2n-1})\big).$$

**A NTT é uma mudança de base que diagonaliza todas as matrizes negacíclicas ao mesmo tempo.** Os autovetores são os mesmos para todo $a$, e os autovalores são as avaliações do polinômio. Multiplicar polinômios vira multiplicar coordenada a coordenada, e $T$ pode ser aplicada em $O(n\log n)$ com a estrutura de borboleta da FFT.

### 💻 Código 10 — [`codigo_10_negaciclica_ntt.py`](../codigos/codigo_10_negaciclica_ntt.py)

```bash
python -m codigos.codigo_10_negaciclica_ntt
# entradas fora da diagonal: 0
# diagonal:             [5, 9, 13, 5, 0, 11, 8, 8]
# a nas raízes ζ^(2k+1): [5, 9, 13, 5, 0, 11, 8, 8]
```

No ML-KEM, $q=3329$ e $3328=2^8\cdot13$. Existe raiz 256-ésima da unidade ($\zeta=17$), mas não 512-ésima, então $x^{256}+1$ se fatora só até 128 fatores **quadráticos**. A matriz fica diagonal **por blocos $2\times2$**, o que explica a "multiplicação de base" de grau 1 que aparece no padrão.

## ✏️ Exercícios

1. Escreva $M_a$ para $a(x)=1+2x$ em $\mathbb{Z}_{17}[x]/(x^4+1)$ e verifique que $M_aM_b=M_{ab}$ para $b(x)=x$.
2. Por que o erro precisa ser pequeno e aleatório? O que acontece se $e$ for sempre $(1,1,\dots,1)$?
3. Com $q=3329$ e erros em $\lbrace-2,\dots,2\rbrace$, qual o maior $m$ que garante decifração correta da cifra de Regev no pior caso?
4. Verifique que 17 tem ordem 256 módulo 3329.

[Respostas](respostas.md#capítulo-8)
