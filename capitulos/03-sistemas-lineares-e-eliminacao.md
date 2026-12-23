# Capítulo 3 · Sistemas lineares e eliminação gaussiana

[⬅ Capítulo 2](02-matrizes-e-transformacoes.md) · [Índice](../README.md) · [Capítulo 4 ➡](04-algebra-linear-na-criptografia-simetrica.md)

Resolver $Ax=b$ é a operação mais importante da álgebra linear computacional, e também uma das armas mais antigas da criptoanálise: **se um segredo entra linearmente nas observações, ele cai.**

## 3.1 O algoritmo

A eliminação gaussiana aplica três operações elementares às linhas de $[A\mid b]$: trocar duas linhas, multiplicar uma linha por um escalar invertível e somar a uma linha um múltiplo de outra. Nenhuma altera o conjunto de soluções. O objetivo é a **forma escalonada reduzida**: cada linha não nula começa com um pivô 1, os pivôs andam para a direita e cada coluna de pivô tem zeros fora do pivô.

> **Teorema 3.1 (Custo e estrutura das soluções).** A eliminação numa matriz $n\times n$ usa $O(n^3)$ operações. Se $Ax=b$ sobre $\mathbb{F}_q$ tem solução, o conjunto de soluções é $x_0+\mathrm{Nuc}\,A$, com exatamente $q^{\,n-\mathrm{posto}\,A}$ elementos.

Sobre $\mathbb{F}_p$ o algoritmo é idêntico ao dos reais, trocando a divisão pelo **inverso modular**. Sobre $\mathbb{F}_2$ é ainda mais simples: o único pivô possível é 1 e "somar um múltiplo" é fazer XOR de linhas, o que permite empacotar 64 entradas numa palavra de máquina. É assim que ataques algébricos lidam com sistemas de milhões de variáveis.

### 💻 Código 1 — [`codigo_01_eliminacao_gaussiana.py`](../codigos/codigo_01_eliminacao_gaussiana.py)

As funções `escalonar_mod`, `resolver_mod` e `inversa_mod` ficam em [`codigos/comum.py`](../codigos/comum.py), porque vários programas as reaproveitam:

```python
def escalonar_mod(M, p):
    """Forma escalonada reduzida de M sobre Z_p, p primo."""
    M = [[x % p for x in linha] for linha in M]
    linhas, colunas = len(M), len(M[0])
    pivos, r = [], 0
    for c in range(colunas):
        piv = next((i for i in range(r, linhas) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]                  # troca de linhas
        inv = pow(M[r][c], -1, p)
        M[r] = [x * inv % p for x in M[r]]           # pivô vira 1
        for i in range(linhas):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        pivos.append(c); r += 1
    return M, pivos
```

`resolver_mod` também detecta sistemas incompatíveis (Exercício 3.4): isso acontece quando um pivô cai na coluna de $b$.

![Figura 3.1](../figuras/fig_3_1_eliminacao_gaussiana_f2.png)

*Figura 3.1. Eliminação sobre $\mathbb{F}_2$ numa matriz aleatória $10\times14$, com os pivôs destacados. Como previsto pelo Teorema 1.7, uma matriz aleatória larga tem posto completo com alta probabilidade.*

## 3.2 Sobre $\mathbb{Z}_n$, quando $n$ não é primo

Em $\mathbb{Z}_n$ com $n$ composto, nem todo pivô é invertível. A eliminação ainda funciona se escolhermos pivôs invertíveis; quando não existem, usa-se o **Teorema Chinês do Resto**: resolve-se o sistema módulo cada fator primo de $n$ e combinam-se as soluções. Para $n=26=2\cdot13$, resolve-se sobre $\mathbb{F}_2$ e sobre $\mathbb{F}_{13}$.

## 3.3 Primeira vítima: a cifra de Hill

A cifra de Hill (1929) divide o texto em blocos de $k$ letras, vistos como vetores em $\mathbb{Z}_{26}^k$, e cifra com uma matriz-chave $K$ invertível módulo 26:

$$c=Kp\pmod{26},\qquad p=K^{-1}c\pmod{26}.$$

> **Teorema 3.2 (Ataque de texto claro conhecido).** Se o atacante conhece $k$ blocos de texto claro $p_1,\dots,p_k$ e os cifrados correspondentes, e $P=[p_1\cdots p_k]$ é invertível módulo 26, então
>
> $$K=CP^{-1}\pmod{26},\qquad C=[c_1\cdots c_k].$$

*Prova.* Empilhando $c_i=Kp_i$ como colunas, $C=KP$. Multiplique à direita por $P^{-1}$. $\square$

### 💻 Código 2 — [`codigo_02_cifra_de_hill.py`](../codigos/codigo_02_cifra_de_hill.py)

```bash
python -m codigos.codigo_02_cifra_de_hill
# HELP -> HIAT
# chave recuperada: [[3, 3], [2, 5]]
```

Com $k=2$, **quatro letras conhecidas bastam**. A lição vale muito além da Hill: *toda cifra linear sobre o texto claro é quebrada por álgebra linear, por maior que seja a chave.* Cifras modernas precisam de componentes não lineares, e projetá-las é garantir que nenhuma aproximação linear seja boa demais ([Capítulo 4](04-algebra-linear-na-criptografia-simetrica.md)).

## 3.4 Linearização: quando o sistema não é linear

Muitos ataques algébricos produzem equações polinomiais (por exemplo, quadráticas) sobre $\mathbb{F}_2$. A **linearização** troca cada monômio $x_ix_j$ por uma nova variável $y_{ij}$. Com $n$ variáveis originais há até $n+\binom{n}{2}$ incógnitas; com equações independentes suficientes, a eliminação gaussiana resolve o sistema. Métodos como **XL** e as **bases de Gröbner** (F4/F5) refinam essa ideia, multiplicando equações por monômios para gerar mais equações. A quebra do esquema multivariado Rainbow combina essa álgebra com a estrutura específica do esquema.

## ✏️ Exercícios

1. Cifre `TEXT` com a chave do Código 2 e confira à mão.
2. Por que a chave $`K=\begin{pmatrix}2&4\\1&3\end{pmatrix}`$ não serve para a cifra de Hill? (Calcule $\det K$.)
3. Quantas equações quadráticas aleatórias em 20 variáveis sobre $\mathbb{F}_2$ seriam necessárias para a linearização pura funcionar?
4. No Código 1, modifique `resolver_mod` para detectar sistemas incompatíveis. *(Já implementado em `comum.py`.)*

[Respostas](respostas.md#capítulo-3)
