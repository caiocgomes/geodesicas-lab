# Validação do mapa de fases Q ≠ 0

## Método

Fixamos `a = 0.9` e `L = 2.0`. Varremos `E` em `[0.80, 1.05]` e `Q` em `[0, 20]` em uma grade de 401 por 401 pontos, 160801 no total. Cada ponto é classificado pela estrutura de raízes de `R` acima do horizonte e de `Theta` em `(0, pi)`, sem integrar a órbita. A integração por Christoffel entra apenas como conferência independente, em uma amostra de 12 pontos.

Unidades: `G = c = M = 1`. O horizonte é

```text
r+ = 1 + sqrt(1 - a^2) = 1.4358898944
```

O código é `mapa_fases_q.py`, executável com `.venv/bin/python mapa_fases_q.py`. O JSON completo fica em `resultados_mapa_q.json`.

## Equações

As equações de Carter para partículas massivas (`mu = 1`) são

```text
Sigma^2 (dr/dlambda)^2 = R(r)
Sigma^2 (dtheta/dlambda)^2 = Theta(theta)

R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + r^2]
Theta(theta) = Q + a^2 (E^2 - 1) cos^2(theta) - L^2 cot^2(theta)
Delta = r^2 - 2r + a^2
Sigma = r^2 + a^2 cos^2(theta)
```

Para tratar `Theta` sem singularidade, usamos `u = cos^2(theta)`. Com `A = a^2 (E^2 - 1)`,

```text
Theta = P(u) / (1 - u)
P(u) = -A u^2 + (A - Q - L^2) u + Q
```

Como `P(0) = Q` e `P(1) = -L^2`, para `Q > 0` existe exatamente uma raiz de `P` em `(0, 1)`, e a região permitida é um cinto em torno do equador. Para `Q = 0` a região degenera no próprio equador, `theta = pi/2`, onde `Theta` e `dTheta/dtheta` se anulam. É essa degenerescência que faz a linha `Q = 0` reproduzir o mapa equatorial anterior.

## Regra de classificação

1. Achar as raízes reais de `R` acima de `r+` e as raízes de `Theta` em `(0, pi)`.
2. Se não há região permitida em `R` ou em `Theta`, o ponto é `sem órbita`.
3. Se existe um intervalo permitido limitado em `r` e `Theta` tem região permitida, o ponto é `ligada`.
4. Senão, se existe um intervalo proibido em `R` separando o horizonte do infinito e `Theta` tem região permitida, o ponto é `escapante`.
5. Senão, o ponto é `capturada`.

O intervalo limitado tem prioridade, como no mapa equatorial anterior. A banda permitida adjacente ao horizonte é registrada em cada ponto.

## Contagens na grade 401 x 401

```text
ligada       20260   12.60%
capturada   119032   74.02%
escapante    21509   13.38%
sem órbita       0    0.00%
```

A banda adjacente ao horizonte existe em todos os 160801 pontos. Não há ponto `sem órbita` nesta fatia, e a razão é analítica. No horizonte,

```text
R(r+) = [E(r+^2 + a^2) - aL]^2
```

Para `E` em `[0.80, 1.05]`, o termo `E(r+^2 + a^2) - aL` varia de `0.4974` a `1.2154`, sempre positivo. Logo `R(r+) > 0` e existe uma banda permitida logo acima do horizonte. Além disso, `Theta(pi/2) = Q >= 0`, então o equador sempre permite o movimento em `theta`. As duas condições nunca falham ao mesmo tempo nesta fatia.

## Linha Q = 0

A linha `Q = 0` foi comparada ponto a ponto com `mapa_fases.rotulo_kerr` em `L = 2.0`, para os mesmos 401 valores de `E` da grade.

```text
pontos iguais: 401 de 401
divergências: 0
```

A concordância é exata porque, em `Q = 0`, o polinômio de `R` é idêntico ao do mapa equatorial e a condição de `Theta` degenera no equador.

## Ponto de controle não planar

O ponto integrado em `kerr_geodesics.py` tem `a = 0.9`, `E = 0.9571170199`, `L = 1.9988020352` e `Q = 9.6557886232`.

Com o `L` exato:

```text
rótulo: ligada
raízes de R: 1.5666193907, 10.0000000328, 11.7576866816
erros contra 1.566619, 10.000000, 11.757687:
  3.9e-7, 3.3e-8, -3.2e-7
raízes de Theta: 0.5727459892, 2.5688466644
erros contra 0.572746, 2.568847: -1.1e-8, -3.4e-7
banda junto ao horizonte: [1.4358898944, 1.5666193907]
```

A integração existente dá `r` em `[10.0000, 11.7577]` e `theta` em `[0.572746, 2.568847]`. As raízes de `R` e de `Theta` reproduzem os dois intervalos. A banda extra entre o horizonte e `1.566619` é uma banda de captura, não de órbita ligada.

Com `L = 2.0`, o mesmo ponto continua `ligada`, com pequenas diferenças:

```text
raízes de R: 1.5661996853, 10.0366926054, 11.7215749485
raízes de Theta: 0.5730185150, 2.5685741386
diferença máxima em r: 0.0367
```

A diferença entre `L = 1.9988020352` e `L = 2.0` desloca as raízes em até `0.0367`, mas não muda o rótulo.

O ponto de controle fica muito perto da borda inferior da faixa `ligada`. Em `Q = 9.6558`, a fronteira `capturada` para `ligada` está em `E = 0.956903`, e o ponto está apenas `0.00021` acima dela. Na grade de 401 por 401, o centro do pixel mais próximo é `(E = 0.956875, Q = 9.65)`, que é `capturada`. Para que a estrela caia visualmente na zona azul, a figura foi renderizada com uma grade de exibição de 801 por 801, que resolve a faixa. As contagens e o mapa de dados continuam na grade de 401 por 401. O pixel da estrela na figura é `ligada`.

## Degenerescência em a = 0

Com `a = 0`, `R` depende de `L^2 + Q`, não de `L` e `Q` separadamente. Testamos `E = 0.97` com os pares `(L = 2, Q = 8)` e `(L = 3, Q = 3)`, ambos com `L^2 + Q = 12`.

```text
raízes de R no par (2, 8): 26.8395014155
raízes de R no par (3, 3): 26.8395014155
erro relativo máximo: 0.000e+00
```

A parte radial é exatamente degenerada. A parte `Theta` não é, porque depende de `L^2` e de `Q` em separado:

```text
(L = 2, Q = 8): theta em [0.6154797087, 2.5261129449], u_max = 2/3
(L = 3, Q = 3): theta em [1.0471975512, 2.0943951024], u_max = 1/4
```

O cinto em `theta` do primeiro par é mais largo. Isso é esperado e não afeta a degenerescência radial.

## Conferência por integração de Christoffel

Amostramos 12 pontos da fatia, quatro por zona integrável, e integramos as equações completas de Christoffel em `(t, r, theta, phi)` com `solve_ivp`. O estado inicial usa `v^r` e `v^theta` obtidos de `R` e `Theta`, com `v^t` e `v^phi` fixados por `E` e `L`. O Christoffel vetorizado do módulo novo foi comparado com o de `kerr_geodesics.py`: a diferença máxima é `0.0`.

| E | Q | raízes | integrado | r integrado | theta integrado |
|---|---|---|---|---|---|
| 0.960 | 6 | ligada | ligada | [3.96, 19.37] | [0.686, 2.455] |
| 0.970 | 10 | ligada | ligada | [6.85, 24.90] | [0.565, 2.577] |
| 0.980 | 14 | ligada | ligada | [8.99, 39.45] | [0.491, 2.650] |
| 0.995 | 18 | ligada | ligada | [99.22, 186.12] | [1.571, 1.957] |
| 0.850 | 8 | capturada | capturada | [1.456, 1.464] | [1.571, 1.616] |
| 0.900 | 2 | capturada | capturada | [1.456, 1.936] | [1.571, 2.180] |
| 0.930 | 10 | capturada | capturada | [1.456, 1.485] | [1.571, 1.700] |
| 0.940 | 18 | capturada | capturada | [1.456, 1.464] | [1.571, 1.618] |
| 1.020 | 8 | escapante | escapante | [3.26, 120] | [0.615, 2.527] |
| 1.030 | 12 | escapante | escapante | [4.73, 120] | [0.523, 2.619] |
| 1.020 | 18 | escapante | escapante | [7.42, 120] | [0.440, 2.701] |
| 1.001 | 6 | escapante | escapante | [2.49, 120] | [0.685, 2.457] |

Resultado: 12 de 12 rótulos iguais. Os erros de conservação de `E`, `L` e `Q` ficaram abaixo de `3e-8` em todos os casos. Para os pontos `escapante`, o valor 120 na coluna de `r` é o limiar de fuga usado para encerrar a integração, não um ponto de retorno.

O ponto `(E = 0.995, Q = 18)` tem um poço largo, com raízes em `9.52` e `188.93`. A integração de `lambda = 2000` cobre `r` de `99.22` a `186.12`, sem cruzar o horizonte nem escapar. A classificação `ligada` está correta, mas o intervalo integrado não percorre o poço inteiro dentro do tempo de integração.

## Limitações

- A classificação é cinemática. Ela diz onde a órbita pode existir, não se ela é estável ou periódica.
- O mapa não distingue zoom-whirl nem órbitas ressonantes. Todos os poços limitados entram em `ligada`.
- A grade de 401 por 401 tem resolução finita. Fronteiras com largura menor que um pixel podem aparecer deslocadas. O caso mais visível é o ponto de controle.
- A figura usa 801 por 801 pontos para exibir a faixa ligada perto do controle. As contagens do texto e do JSON usam 401 por 401.
- A conferência por integração usa derivadas numéricas do Christoffel, com passo `1e-5`. Ela não substitui uma integração com derivadas analíticas.
- Os pontos `sem órbita` não podem ser integrados, porque não existe condição inicial permitida. Nesta fatia eles nem aparecem.
- A órbita de controle foi integrada em `L = 1.9988020352`, ligeiramente fora da fatia `L = 2.0`. A diferença foi medida e não muda o rótulo.
