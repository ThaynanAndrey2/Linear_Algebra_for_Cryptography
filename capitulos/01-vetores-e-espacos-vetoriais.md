# Capítulo 1 · Vetores e espaços vetoriais

[⬅ Índice](../README.md) · [Capítulo 2 ➡](02-matrizes-e-transformacoes.md)

Álgebra linear estuda objetos que podem ser **somados** e **multiplicados por escalares**, e as funções que respeitam essas duas operações. Na criptografia, os "escalares" raramente são números reais: são **bits** ($\mathbb{F}_2$), **bytes** ($\mathrm{GF}(2^8)$) ou **inteiros módulo um primo** ($\mathbb{Z}_q$). As definições abaixo valem para qualquer corpo; os pontos em que o caso finito se comporta diferente estão destacados.

## 1.1 Corpos: de onde vêm os escalares

> **Definição 1.1 (Corpo).** Um corpo $K$ é um conjunto com duas operações, $+$ e $\cdot$, tais que $(K,+)$ é um grupo abeliano com neutro $0$, $(K\setminus\lbrace 0\rbrace,\cdot)$ é um grupo abeliano com neutro $1$, e vale a distributividade $a(b+c)=ab+ac$.

Exemplos: $\mathbb{Q}$, $\mathbb{R}$, $\mathbb{C}$; $\mathbb{F}_p=\mathbb{Z}_p$ para $p$ primo; $\mathbb{F}_{p^n}=\mathbb{F}_p[x]/(f)$ com $f$ irredutível de grau $n$. O AES usa

$$\mathbb{F}_{2^8}=\mathbb{F}_2[x]/(x^8+x^4+x^3+x+1).$$

Já $\mathbb{Z}_{26}$ **não** é corpo: $2$ e $13$ não têm inverso. Isso vai importar na cifra de Hill ([Capítulo 3](03-sistemas-lineares-e-eliminacao.md)).

## 1.2 Espaços vetoriais

> **Definição 1.2 (Espaço vetorial).** Um espaço vetorial sobre $K$ é um conjunto $V$ com uma soma $V\times V\to V$ e um produto por escalar $K\times V\to V$ tais que $(V,+)$ é grupo abeliano e, para todos $a,b\in K$ e $u,v\in V$:
>
> $$a(u+v)=au+av,\qquad (a+b)u=au+bu,\qquad (ab)u=a(bu),\qquad 1u=u.$$

O exemplo padrão é $K^n$ com operações coordenada a coordenada. Outros: os polinômios de grau $<n$ (isomorfos a $K^n$ pelos coeficientes) e as matrizes $m\times n$.

> 🔐 **Na criptografia 1.3 — bytes são vetores.** Um byte é um vetor de $\mathbb{F}_2^8$, e somar bytes é fazer **XOR** bit a bit. Como todo elemento de $\mathbb{F}_2$ é seu próprio oposto, $x+x=0$: somar e subtrair são a mesma operação. A cifra de fluxo $c=m\oplus k$ é uma soma de vetores em $\mathbb{F}_2^n$, e decifrar é somar $k$ de novo.

## 1.3 Combinações lineares, independência e bases

> **Definição 1.4.** Uma *combinação linear* de $v_1,\dots,v_k$ é $a_1v_1+\dots+a_kv_k$; o conjunto de todas elas é o *espaço gerado* $\mathrm{span}(v_1,\dots,v_k)$.
>
> **Definição 1.5.** Os vetores são *linearmente independentes* se $a_1v_1+\dots+a_kv_k=0$ implica $a_1=\dots=a_k=0$. Uma *base* é um conjunto independente que gera $V$; todas têm o mesmo tamanho, a *dimensão*.

> **Teorema 1.6 (Coordenadas).** Se $v_1,\dots,v_n$ é base de $V$, todo $x\in V$ se escreve de modo único como $x=\sum_i a_iv_i$. Logo $V\cong K^n$ e, se $K=\mathbb{F}_q$, $|V|=q^n$.

*Prova.* Existência: a base gera $V$. Unicidade: se $\sum a_iv_i=\sum b_iv_i$, então $\sum(a_i-b_i)v_i=0$ e a independência força $a_i=b_i$. Cada uma das $n$ coordenadas assume $q$ valores. $\square$

A contagem $|V|=q^n$ é a primeira grande diferença em relação aos reais: espaços sobre corpos finitos são **finitos**, e perguntas como "qual a probabilidade de $k$ vetores aleatórios serem independentes?" têm respostas exatas.

> **Teorema 1.7 (Vetores aleatórios quase sempre são independentes).** Sorteando $k\le n$ vetores uniformes em $\mathbb{F}_q^n$, a probabilidade de serem independentes é
>
> $$P_{n,k}=\prod_{i=0}^{k-1}\left(1-q^{\,i-n}\right).$$
>
> Uma matriz quadrada aleatória $n\times n$ sobre $\mathbb{F}_2$ é invertível com probabilidade $\prod_{i=1}^{n}(1-2^{-i})\to 0{,}2888\ldots$

*Prova.* O $(i+1)$-ésimo vetor precisa evitar o subespaço gerado pelos $i$ anteriores, que tem $q^i$ elementos entre os $q^n$ possíveis. $\square$

Na prática: ataques que montam sistemas lineares aleatórios sobre $\mathbb{F}_2$ precisam de **poucas equações a mais** do que incógnitas para atingir posto completo. O teste `test_teorema_1_7_probabilidade_de_inversibilidade` confere isso por simulação.

## 1.4 Peso e distância de Hamming

> **Definição 1.8.** O *peso* $\mathrm{wt}(x)$ é o número de coordenadas não nulas de $x$. A *distância de Hamming* é $d(x,y)=\mathrm{wt}(x-y)$: o número de posições em que os vetores diferem.

A distância de Hamming é uma métrica e conta quantos bits um canal ruidoso, ou um atacante, precisa trocar. Existem $\binom{n}{w}$ vetores de peso $w$ em $\mathbb{F}_2^n$, e essa contagem governa o custo dos ataques a códigos ([Capítulo 5](05-codigos-lineares.md)).

## 1.5 Produto escalar sobre $\mathbb{F}_2$: a paridade mascarada

Sobre qualquer corpo, $a\cdot x=\sum_i a_ix_i$. Sobre $\mathbb{F}_2$ isso tem uma leitura muito concreta:

$$a\cdot x=\bigoplus_{i\,:\,a_i=1}x_i=\text{paridade dos bits de }x\text{ selecionados pela máscara }a.$$

A criptoanálise linear ([Capítulo 4](04-algebra-linear-na-criptografia-simetrica.md)) procura máscaras $a,b$ tais que $a\cdot x$ e $b\cdot S(x)$ coincidam com probabilidade longe de $1/2$.

> **Exemplo 1.9 (vetores auto-ortogonais).** Sobre $\mathbb{R}$, $x\cdot x=\lVert x\rVert^2>0$ para $x\ne0$. Sobre $\mathbb{F}_2$, $(1,1)\cdot(1,1)=1+1=0$: um vetor não nulo pode ser "ortogonal a si mesmo". Em geral $x\cdot x=\mathrm{wt}(x)\bmod 2$. Por isso a geometria euclidiana do [Capítulo 6](06-produto-interno-e-projecoes.md) só vale sobre $\mathbb{R}$ ou $\mathbb{C}$, e reticulados vivem em $\mathbb{R}^n$.

## 💻 No código

O [Código 1](../codigos/codigo_01_eliminacao_gaussiana.py) mostra que $\lbrace(1,1,0),(0,1,1),(1,0,1)\rbrace$ tem posto 2 sobre $\mathbb{F}_2$ e posto 3 sobre $\mathbb{F}_3$:

```bash
python -m codigos.codigo_01_eliminacao_gaussiana
# pivôs sobre F_2: [0, 1]
# pivôs sobre F_3: [0, 1, 2]
```

## ✏️ Exercícios

1. Quantos vetores tem $\mathbb{F}_3^4$? Quantos deles têm peso exatamente 2?
2. Mostre que $\lbrace(1,1,0),(0,1,1),(1,0,1)\rbrace$ é linearmente dependente sobre $\mathbb{F}_2$, mas independente sobre $\mathbb{F}_3$. (Compare com a saída do Código 1.)
3. Calcule numericamente $\prod_{i=1}^{n}(1-2^{-i})$ para $n=1,2,3,10$ e interprete.
4. Prove que $d(x,z)\le d(x,y)+d(y,z)$.

[Respostas](respostas.md#capítulo-1)
