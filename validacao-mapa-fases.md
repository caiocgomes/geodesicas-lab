# Validação do mapa de fases

Este documento registra o método, as fórmulas, os números e as limitações do mapa de fases de geodésicas tipo-tempo em Schwarzschild e Kerr equatorial. Tudo o que está aqui foi produzido por `mapa_fases.py` e `tests.py`, com unidades `G = c = M = 1`.

## Objetivo

Varrer o plano `(E, L)` e classificar cada ponto em quatro categorias: `ligada`, `capturada`, `escapante` e `sem órbita`. A classificação usa a estrutura de raízes de `F(r) = E^2 - V_eff(r)`, não a integração das equações de movimento. A integração entra depois, em uma amostra, como conferência independente.

A validação central é esta: o caso Kerr com `a = 0` precisa reproduzir Schwarzschild ponto a ponto.

## Método

### Grade

```text
E de 0.80 a 1.05, 401 valores
L de 0.00 a 8.00, 401 valores
160801 pontos por mapa
```

Cada ponto é classificado de forma independente. Não há suavização nem interpolação entre células.

### Schwarzschild

Com `f(r) = 1 - 2M/r`, o potencial efetivo tipo-tempo é

```text
V_eff(r) = (1 - 2M/r) (1 + L^2/r^2)
F(r)    = E^2 - V_eff(r)
```

Multiplicando `F` por `r^3`, o problema vira um polinômio cúbico:

```text
P(r) = (E^2 - 1) r^3 + 2M r^2 - L^2 r + 2M L^2
F(r) = P(r) / r^3
```

As raízes reais de `P` acima de `r = 2M` são os pontos de retorno. O código usa `numpy.roots`, refina cada raiz com Newton e avalia o sinal de `F` no meio de cada intervalo entre raízes consecutivas. A classificação vem do padrão de sinais, não do número de raízes.

### Kerr equatorial

A equação radial de Carter, com `Q = 0` e normalização tipo-tempo, é

```text
Sigma^2 (dr/dlambda)^2 = R(r)
R(r) = [E(r^2 + a^2) - a L]^2 - Delta [(L - aE)^2 + r^2]
Delta = r^2 - 2Mr + a^2
```

No plano equatorial, `Sigma = r^2`, então

```text
(dr/dlambda)^2 = R(r) / r^4
```

e o papel de `F` é feito por `R(r)/r^4`. O horizonte é `r+ = M + sqrt(M^2 - a^2)`, e as raízes são filtradas acima dele.

#### Correção necessária na fórmula do enunciado

O enunciado pede `R(r) = [E(r^2+a^2) - aL]^2 - Delta [(L-aE)^2]`, sem o termo `+ r^2` dentro do colchete. Essa forma não descreve geodésicas tipo-tempo. Com `a = 0` ela vira

```text
(dr/dlambda)^2 = E^2 - (1 - 2M/r) L^2/r^2
```

que é o potencial efetivo de fótons. Partículas massivas têm o termo de massa `mu^2 Sigma = r^2` dentro do colchete, como na equação de Carter completa:

```text
R(r) = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + mu^2 r^2]
```

O código usa a forma com `mu^2 r^2` e `Q = 0`. A diferença é grande e foi medida na grade de 101 por 81 pontos:

```text
com a fórmula do enunciado (sem r^2):  ligada 0,     capturada 8181, escapante 0
com o termo de massa (tipo-tempo):     ligada 292,   capturada 7079, escapante 810
```

Sem o termo de massa não existe órbita ligada nenhuma, e o critério de 99% de concordância com Schwarzschild seria impossível de cumprir. Com o termo, a concordância é exata.

Essa correção também deixa a validação mais forte: em `a = 0`, `R(r) = r · P(r)` de forma exata. A checagem numérica em 200 pontos aleatórios deu erro relativo máximo de `8.5e-14` entre `R(r)` e `r P(r)`.

### Regra de classificação

A regra do enunciado foi implementada com uma precisão necessária: um intervalo limitado onde `F > 0` conta como ligado apenas quando os dois pontos de retorno estão acima do horizonte. O intervalo `(r+, r1)` toca o horizonte e não é uma órbita ligada, é uma órbita de queda.

Com `A` sendo o conjunto aberto onde `F > 0` em `(r+, infinito)`:

1. `A` vazio: `sem órbita`.
2. `A` tem uma componente limitada `(r1, r2)` com `r1 > r+`: `ligada`.
3. O infinito é permitido e existe um intervalo proibido `F < 0` entre o horizonte e o infinito: `escapante`.
4. Caso contrário: `capturada`.

A ordem importa. Se as duas coisas existirem ao mesmo tempo, `ligada` tem prioridade, como no enunciado.

O caso `E > 1` sem barreira fica em `capturada` por construção da regra: não existe intervalo proibido separando o horizonte do infinito. Vale registrar a convenção: o mesmo ponto também admite uma órbita que sai para o infinito, que é a solução com a velocidade radial invertida. O rótulo descreve a órbita que chega de longe e cruza o horizonte.

### Distância às fronteiras

A comparação ponto a ponto ignora os pontos perto das fronteiras. A distância é euclidiana nas coordenadas normalizadas

```text
u = L / 8
v = (E - 0.80) / 0.25
```

e o corte é `distância < 0.01`. A distância é calculada com transformada de distância sobre a máscara de células vizinhas com rótulo diferente, com amostragem `1/400` em cada eixo. Na grade de 401 por 401, isso corresponde a 4 células em cada direção.

## Resultados de Schwarzschild

### Contagem na grade

```text
ligada       6089   3.7867%
capturada  139248  86.5965%
escapante   15464   9.6169%
sem órbita      0   0.0000%
```

### Fronteiras analíticas

`E_estavel = sqrt(V_min(L))` e `E_instavel = sqrt(V_max(L))`, com os extremos em `r = (L^2/2M)(1 ± sqrt(1 - 12M^2/L^2))`.

```text
L       E_estavel      E_instavel
3.4641  0.942809042    0.942809042
3.5000  0.944911183    0.945610858
4.0000  0.962250449    1.000000000
5.0000  0.977767361    1.141591103
6.0000  0.985112158    1.302390380
8.0000  0.991891510    1.649198271
```

Dois valores merecem destaque. Em `L = sqrt(12)` as duas curvas se encontram em `E = sqrt(8/9) = 0.942809042`, que é a ISCO. Em `L = 4` o máximo do potencial vale exatamente `V_max = 1`, com `r_max = 4M`. É por isso que a região `escapante` só começa em `L > 4` sobre a linha `E = 1`.

### Precisão das fronteiras

Para cada `L`, o código bissecta o rótulo entre a borda analítica e o topo da banda e compara com `sqrt(V_min(L))`. Com 90 iterações:

```text
L=3.47  erro 1.1e-16
L=3.50  erro 2.2e-16
L=3.80  erro 0
L=4.00  erro 0
L=4.50  erro 0
L=5.00  erro 0
L=6.00  erro 0
L=7.00  erro 1.1e-16
L=8.00  erro 1.1e-16
```

O pior erro é `2.2e-16`, o épsilon de ponto flutuante. A fronteira do mapa é a curva analítica.

### L crítico

Para `E > 1`, a barreira existe quando `V_max(L) > E^2`. A curva que separa `capturada` de `escapante` é:

```text
E      L_critico
1.00   4.000000
1.01   4.078874
1.02   4.155748
1.05   4.377090
```

## Kerr com a = 0

O mapa de Kerr com `a = 0` foi calculado pela via de Kerr, com `r+ = 2M` e `R(r)/r^4`, sem chamar nenhuma função de Schwarzschild. As contagens são idênticas:

```text
ligada       6089   3.7867%
capturada  139248  86.5965%
escapante   15464   9.6169%
sem órbita      0   0.0000%
```

### Concordância ponto a ponto

```text
pontos na grade                 160801
pontos perto das fronteiras       5124
pontos válidos                  155677
pontos iguais                   155677
taxa nos pontos válidos        100.0000%
taxa em todos os pontos        100.0000%
```

Não houve nenhum ponto de divergência, nem perto das fronteiras. O critério de 99% é cumprido com folga, e a causa é estrutural: `R(r) = r P(r)` em `a = 0`, então as duas implementações resolvem o mesmo polinômio.

## Kerr com a = 0.9

### Contagem na grade

```text
ligada      12821   7.9732%
capturada  126522  78.6823%
escapante   21458  13.3444%
sem órbita      0   0.0000%
```

A região ligada mais que dobra de tamanho em relação a Schwarzschild. A ISCO prograde cai para `r = 2.320883 M`, e o poço de potencial passa a existir a partir de `L = 2.099785`, bem abaixo de `sqrt(12) = 3.464102`.

### Valores da ISCO prograde

```text
r_ISCO    2.320883041762 M
E_ISCO    0.844247008006
L_ISCO    2.099784756124
horizonte 1.435889894354 M
fóton     1.557854627423 M
```

Os valores de `(E, L)` foram obtidos resolvendo `R = 0` e `dR/dr = 0` na órbita circular, e não por ajuste sobre a grade. No ponto calculado, `R` vale `-5.3e-15` e `dR/dr` vale `-1.8e-9`, ou seja, o resíduo é de arredondamento.

### Diferença qualitativa

O corte em `L = 2.5` mostra a mudança. Em Schwarzschild o ponto `(E=0.90, L=2.5)` é `capturada`. Em Kerr com `a = 0.9`, o mesmo ponto é `ligada`, com uma banda que vai de `E = 0.8996` a `E = 0.9588`. O arrasto de referenciais desloca a fronteira para a esquerda e para baixo.

## Conferência por integração

A classificação por raízes foi conferida contra a integração de

```text
r'' = F'(r) / 2
```

em tempo próprio, com eventos de cruzamento do horizonte, saída para `r = 1000M` e pontos de retorno. A condição inicial é escolhida dentro do componente permitido mais externo, sem consultar o rótulo.

```text
Schwarzschild: 12 de 12 pontos concordam
Kerr a=0.9:    12 de 12 pontos concordam
```

A amostra cobre os quatro regimes: queda, órbita ligada com 7 a 11 retornos, espalhamento com 1 retorno e captura sem retorno. Nenhuma divergência.

## Sobre a categoria "sem órbita"

Ela existe no código e é testada, mas não aparece como região preenchida em nenhum dos três mapas. O motivo é estrutural.

Em Schwarzschild, `F(r+) = E^2`. Para qualquer `E > 0`, existe uma vizinhança do horizonte onde `F > 0`. Logo, não existe ponto com o conjunto permitido vazio.

Em Kerr, `R(r+) = [2M r+ E - a L]^2 / r+^4`. O valor é positivo, exceto sobre a curva

```text
L = 2M r+ E / a
```

Sobre essa curva, se `dR/dr < 0`, então `R < 0` em toda a vizinhança e o ponto é `sem órbita`. É um conjunto de medida nula, uma curva no plano `(E, L)`. A grade de 401 por 401 não cai exatamente sobre ela. Os pontos mais próximos ficam a `1e-5` da curva e são `capturada`, com uma região permitida de largura da ordem de `1e-9 M`.

A categoria é exercitada por um teste sintético, com `F(r) = -1`, para garantir que o ramo do classificador funciona.

## Limitações

- O fundo é fixo. Não há backreaction, radiação gravitacional nem self-force.
- O mapa é de geodésicas tipo-tempo no plano equatorial, com `Q = 0`. Não cobre geodésicas nulas nem movimento fora do plano.
- Em Kerr o potencial efetivo depende de `E` e de `L`, não só de `L`. As fronteiras do mapa são os lugares geométricos de órbitas circulares, obtidos de `R = 0` e `dR/dr = 0` para cada raio, e não curvas de um `V_eff(L)` fixo.
- O rótulo de `E > 1` sem barreira é uma convenção: descreve a órbita que chega de longe. A solução com velocidade invertida escapa.
- Em pontos exatamente sobre uma fronteira, o rótulo é sensível a arredondamento. É o caso da ISCO exata e de `L = 4` com `E = 1`, onde há raiz dupla. A comparação entre mapas exclui a vizinhança de 1% das fronteiras por esse motivo.
- A conferência por integração usa 12 pontos por métrica. Ela valida o método nos quatro regimes, não cada um dos 160801 pontos.
- A máscara de 1% é calculada na grade. O valor exato da distância tem a resolução de uma célula.
- A ISCO retrógrada de Kerr com `a = 0.9` fica em `L < 0` e não aparece na grade, que começa em `L = 0`.

## Como reproduzir

```bash
cd /opt/data/projetos/fisica/geodesicas
.venv/bin/python mapa_fases.py
.venv/bin/python -m unittest -v
```

O primeiro comando gera as quatro figuras, o arquivo `resultados_mapa.json` e imprime as contagens e a conferência por integração. O segundo roda 21 testes, incluindo a ISCO de Schwarzschild, a concordância de Kerr com `a = 0`, a ISCO prograde de `a = 0.9` e a conferência por integração.

Para uma execução rápida, sem figuras e sem integração:

```bash
.venv/bin/python mapa_fases.py --nE 101 --nL 81 --sem-figuras --sem-integracao
```
