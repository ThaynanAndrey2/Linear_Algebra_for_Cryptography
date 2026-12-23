# Capítulo 11 · Redes neurais e detecção de anomalias como álgebra linear

[⬅ Capítulo 10](10-computacao-quantica.md) · [Índice](../README.md) · [Capítulo 12 ➡](12-ataques-adversariais.md)

## 11.1 Uma rede neural é uma sequência de transformações afins

Uma rede de $L$ camadas calcula

$$h_0=x,\qquad z_\ell=W_\ell h_{\ell-1}+b_\ell,\qquad h_\ell=\sigma(z_\ell),\qquad f(x)=h_L,$$

com $\sigma$ aplicada coordenada a coordenada (ReLU, tanh, sigmoide). Sem $\sigma$, a rede inteira seria $W_L\cdots W_1x+c$, **uma única transformação afim** ([Capítulo 2](02-matrizes-e-transformacoes.md)). Toda a capacidade expressiva vem de intercalar álgebra linear com não linearidades, **assim como numa cifra de blocos**.

## 11.2 Gradientes: a regra da cadeia em forma de matriz

Treinar é minimizar uma perda $\mathcal{J}$ ajustando os $W_\ell$. A retropropagação é a regra da cadeia escrita com jacobianas. Com $\delta_\ell=\partial\mathcal{J}/\partial z_\ell$:

$$\delta_\ell=(W_{\ell+1}^\top\delta_{\ell+1})\odot\sigma'(z_\ell),\qquad \frac{\partial\mathcal{J}}{\partial W_\ell}=\delta_\ell h_{\ell-1}^\top,\qquad \frac{\partial\mathcal{J}}{\partial b_\ell}=\delta_\ell.$$

O gradiente de cada matriz de pesos é um **produto externo** (matriz de posto 1), e o sinal de erro volta pela rede multiplicado pelas **transpostas** das matrizes de pesos. O mesmo mecanismo, aplicado à entrada em vez dos pesos, dá $\nabla_x\mathcal{J}$, usado nos ataques do [próximo capítulo](12-ataques-adversariais.md).

## 11.3 PCA: o subespaço do comportamento normal

Seja $X\in\mathbb{R}^{m\times d}$ a matriz de telemetria centrada ($m$ eventos, $d$ atributos, média subtraída), com covariância $\Sigma=X^\top X/(m-1)$. Pela SVD $X=USV^\top$:

$$\Sigma=V\frac{S^2}{m-1}V^\top,$$

então as colunas de $V$ (as **componentes principais**) são os autovetores de $\Sigma$, e a variância na direção $v_i$ é $\sigma_i^2/(m-1)$. Se os atributos dependem de poucos fatores latentes (horário, carga, tipo de usuário), poucos $\sigma_i$ são grandes e o resto é ruído.

> **Teorema 11.1 (Detecção pelo subespaço residual).** Seja $P_k=V_kV_k^\top$ o projetor nas $k$ primeiras componentes. Todo evento centrado $x$ se decompõe em $x=P_kx+(I-P_k)x$, e a pontuação de anomalia
>
> $$Q(x)=\lVert(I-P_k)x\rVert_2^2$$
>
> é a distância quadrada ao subespaço normal. Pela otimalidade de Eckart–Young, $P_k$ é o subespaço de dimensão $k$ que minimiza a soma de $Q$ sobre os dados de treino.

Esse "método do subespaço" foi usado por Lakhina, Crovella e Diot (2004) para detectar anomalias em tráfego de redes inteiras.

![Figura 11.1](../figuras/fig_11_1_pca.png)

*Figura 11.1. À esquerda, dados normais concentrados perto de uma reta (o subespaço principal) e uma anomalia com resíduo grande. À direita, o espectro do Código 12: dois fatores latentes explicam quase toda a variância.*

## 11.4 O autoencoder linear é a PCA

Um autoencoder com codificador $E\in\mathbb{R}^{k\times d}$, decodificador $D\in\mathbb{R}^{d\times k}$ e sem não linearidades minimiza $\lVert X^\top-DEX^\top\rVert_F^2$. Como $DE$ tem posto $\le k$, Eckart–Young garante que o mínimo é $\sum_{i>k}\sigma_i^2$, atingido quando $DE=P_k$. **Baldi e Hornik (1989)** mostraram que esse problema não tem mínimos locais ruins: todo mínimo local é global, e o subespaço aprendido é o das $k$ primeiras componentes principais (a base dentro dele pode ser qualquer uma).

### 💻 Código 12 — [`codigo_12_pca_autoencoder.py`](../codigos/codigo_12_pca_autoencoder.py)

```bash
python -m codigos.codigo_12_pca_autoencoder
# variância explicada: [0.721 0.276 0.001 0.001 0.001 0.001]
# resíduo: normal 0.142 | anômalo 1.425
# cossenos entre o subespaço do autoencoder e o da PCA: [1. 1.]
```

Os cossenos dos ângulos principais entre o subespaço aprendido por gradiente e o da PCA são 1,0000. O autoencoder **não linear** generaliza essa ideia para "subvariedades" curvas, e por isso detecta padrões que a PCA não vê, ao custo de perder a interpretação geométrica direta.

## 11.5 Distância de Mahalanobis

A distância euclidiana trata todos os atributos igualmente, o que não faz sentido quando eles têm escalas e correlações diferentes. A distância de **Mahalanobis** usa a covariância:

$$d_M^2(x)=(x-\mu)^\top\Sigma^{-1}(x-\mu)=\sum_{i=1}^d\frac{\big(v_i^\top(x-\mu)\big)^2}{\lambda_i}.$$

A segunda forma, pelo teorema espectral, mostra que ela mede o desvio em cada direção principal **em unidades de desvio-padrão daquela direção**. Desvios nas direções de baixa variância (o subespaço residual) pesam muito mais, porque $\lambda_i$ é pequeno: é a mesma intuição do Teorema 11.1, com pesos.

## ✏️ Exercícios

1. Mostre que $\nabla_W\tfrac12\lVert Wx-y\rVert^2=(Wx-y)x^\top$.
2. Prove que $\lVert x\rVert^2=\lVert P_kx\rVert^2+\lVert(I-P_k)x\rVert^2$.
3. Num autoencoder linear, por que o codificador aprendido não precisa ser igual a $V_k^\top$? (Pense em $DE=(DR)(R^{-1}E)$.)
4. Calcule $d_M$ para $x-\mu=(1,1)$ e $\Sigma=\mathrm{diag}(4;\ 0{,}01)$. Compare com a distância euclidiana.

[Respostas](respostas.md#capítulo-11)
