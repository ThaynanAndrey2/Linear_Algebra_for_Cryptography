# Capítulo 12 · A geometria dos ataques adversariais e das explicações

[⬅ Capítulo 11](11-redes-neurais-e-anomalias.md) · [Índice](../README.md) · [Respostas ➡](respostas.md)

## 12.1 A explicação linear dos exemplos adversariais

Considere um classificador linear $f(x)=w^\top x+b$ e uma perturbação $\eta$. A mudança na pontuação é exatamente $w^\top\eta$. Se o atacante pode mudar cada atributo em no máximo $\varepsilon$ ($\lVert\eta\rVert_\infty\le\varepsilon$), a dualidade de Hölder ([Capítulo 6](06-produto-interno-e-projecoes.md)) dá o melhor ataque e seu efeito:

$$\eta^\star=\varepsilon\,\mathrm{sign}(w),\qquad \max_{\lVert\eta\rVert_\infty\le\varepsilon}w^\top\eta=\varepsilon\lVert w\rVert_1.$$

**O ponto crucial é a dimensão.** Se os pesos têm magnitude média $\bar w$, então $\lVert w\rVert_1\approx d\,\bar w$ cresce linearmente com o número de atributos $d$, enquanto a perturbação de cada atributo continua $\varepsilon$. Em alta dimensão, muitas mudanças imperceptíveis somam um efeito grande. Goodfellow, Shlens e Szegedy (2015) usaram esse argumento para explicar por que redes neurais, que se comportam de modo localmente quase linear, são vulneráveis, e propuseram o **Fast Gradient Sign Method**:

$$x_{\text{adv}}=x+\varepsilon\,\mathrm{sign}\big(\nabla_x\mathcal{J}(x,y)\big),$$

que é exatamente a fórmula acima aplicada à aproximação linear da perda.

![Figura 12.1](../figuras/fig_12_1_fgsm_bolas.png)

*Figura 12.1. Bolas $\ell_\infty$ (quadrado) e $\ell_2$ (círculo) de mesmo raio em torno de $x$. O canto do quadrado na direção $\mathrm{sign}(w)$ cruza a fronteira de decisão; a perturbação $\ell_2$ ótima, na direção de $w$, ganha só $\varepsilon\lVert w\rVert_2$.*

### 💻 Código 13 — [`codigo_13_fgsm_lipschitz.py`](../codigos/codigo_13_fgsm_lipschitz.py)

```bash
python -m codigos.codigo_13_fgsm_lipschitz
# escore original: -3.0
# ganho do FGSM: 4.099 = ε||w||_1 = 4.099
# novo escore: 1.099 (cruzou a fronteira)
# maior variação medida: 0.129 <= limite de Lipschitz 1.632
```

Com $d=100$ atributos e $\varepsilon=0{,}05$, uma mudança de 5% em cada atributo leva um ponto "malicioso" (escore $-3$) para o lado "benigno".

## 12.2 Robustez certificada pela norma espectral

Para uma rede com ativações 1-Lipschitz (ReLU, tanh), a composição de camadas dá

$$\lVert f(x)-f(x')\rVert_2\le\Big(\prod_\ell\lVert W_\ell\rVert_2\Big)\lVert x-x'\rVert_2,$$

com $\lVert W_\ell\rVert_2=\sigma_1(W_\ell)$ ([Capítulo 9](09-autovalores-e-svd.md)). Se a margem de decisão em $x$ é $m$ e a constante de Lipschitz é $\mathrm{Lip}$, **nenhuma perturbação com $\lVert\eta\rVert_2<m/\mathrm{Lip}$ muda a classe**. Técnicas como a normalização espectral controlam $\sigma_1$ de cada camada durante o treino para tornar esse certificado útil. O limite costuma ser pessimista: no Código 13, a maior variação medida (0,129) é bem menor que o produto das normas (1,632).

## 12.3 Restrições do domínio de segurança

Em imagens, qualquer $\eta$ pequeno é um ataque válido. Em segurança, não: um executável precisa continuar funcionando, um fluxo de rede precisa respeitar o protocolo e muitos atributos são inteiros ou categóricos. Geometricamente, o atacante não escolhe $\eta$ numa bola, mas num conjunto $\mathcal{A}(x)$ de **modificações realizáveis**. Os ataques que anexam bytes ao fim de um executável, contra a MalConv, são exatamente isso: o conjunto realizável é "mudar só a parte final", e o gradiente escolhe os valores dos bytes. Uma boa avaliação de robustez em segurança modela $\mathcal{A}(x)$ com cuidado; uma bola $\ell_p$ genérica pode tanto superestimar quanto subestimar o atacante.

## 12.4 Explicações baseadas em gradiente

O mapa de saliência $\nabla_xf(x)$ indica quais atributos mais mudariam a saída. Os **gradientes integrados** acumulam o gradiente ao longo do caminho reto de uma referência $x'$ até $x$:

$$\mathrm{IG}_i(x)=(x_i-x_i')\int_0^1\frac{\partial f}{\partial x_i}\big(x'+\alpha(x-x')\big)\,d\alpha,\qquad \sum_i\mathrm{IG}_i=f(x)-f(x').$$

A soma à direita (**completude**) decorre do teorema fundamental do cálculo. Para um modelo linear, $\mathrm{IG}_i=w_i(x_i-x_i')$ exatamente: a atribuição é o termo $i$ do produto interno. Para o autoencoder, a contribuição de cada atributo ao erro de reconstrução é a decomposição coordenada a coordenada de $\lVert x-\hat x\rVert^2$. Em ambos os casos, **a explicação descreve a geometria do modelo, não a intenção de quem gerou o evento.** A função `gradientes_integrados` do Código 13 confere a completude no Exercício 12.3.

## ✏️ Exercícios

1. Para $w=(3,-1,2)$ e $\varepsilon=0{,}1$, calcule $\eta^\star$ e o ganho $\varepsilon\lVert w\rVert_1$.
2. Mostre que o ganho máximo sob $\lVert\eta\rVert_1\le\varepsilon$ é $\varepsilon\lVert w\rVert_\infty$. Que ataque isso descreve?
3. Verifique a completude dos gradientes integrados para $f(x)=x_1x_2$, $x'=0$.
4. Uma rede tem três camadas com $\sigma_1=2$; $1{,}5$ e $3$, e margem 0,9 num ponto. Qual raio $\ell_2$ está certificado?

[Respostas](respostas.md#capítulo-12)
