# Separatriz analítica de Kerr não planar

## O que este texto resolve

A quinta rodada entregou a fatia `(E, Q)` do mapa de fases de Kerr não planar, com `a = 0.9` e `L = 2.0`. A fronteira entre a zona `capturada` e a zona `ligada` apareceu no mapa, mas só como resultado numérico: a curva foi desenhada ponto a ponto pela estrutura de raízes de `R(r)`.

Aqui a mesma fronteira é derivada à mão. A condição de órbita esférica, `R = 0` e `dR/dr = 0`, produz uma quadrática em `E` para cada raio `r`, e depois fornece `Q`. O par `(E(r), Q(r))` desenha a separatriz no plano `(E, Q)` diretamente em `r`, sem varrer a grade do mapa.

Resultados principais, com `G = c = M = 1`:

```text
separatriz em Q = 9.6557886232   E = 0.9569025
ponto de controle integrado      E = 0.9571170199
distância do controle à curva    +0.0002145  (0.0002336 usando o L exato do controle)
erro máximo contra a fronteira numérica do mapa 3.12e-4, metade de um passo da grade
erro do limite a = 0 contra sqrt(V_eff)          1.02e-14
```

O ponto de controle fica 0.00021 acima da curva, do lado ligada, como o mapa já indicava.

## As equações de Carter

Para uma partícula de massa `mu = 1` em Kerr, em coordenadas de Boyer e Lindquist:

```text
Sigma^2 (dr/dlambda)^2       = R(r)
Sigma^2 (dtheta/dlambda)^2   = Theta(theta)
```

com

```text
R(r)         = [E(r^2 + a^2) - aL]^2 - Delta [(L - aE)^2 + Q + r^2]
Theta(theta) = Q + a^2 (E^2 - 1) cos^2(theta) - L^2 cot^2(theta)
Delta        = r^2 - 2r + a^2
r+           = 1 + sqrt(1 - a^2)
```

`E` é a energia, `L` o momento angular na direção do eixo e `Q` a constante de Carter. `R` é literalmente o quadrado da velocidade radial, então `R >= 0` é a condição de movimento permitido em `r`.

## A condição de órbita esférica

Uma órbita esférica tem raio constante. Isso exige que o raio seja ponto de retorno duplo, ou seja,

```text
R(r) = 0        e        dR/dr = 0
```

Para encurtar a álgebra, defina

```text
A = r^2 + a^2
F = E A - a L
S = (L - aE)^2 + Q + r^2
Delta' = 2r - 2
```

Derivando `R = F^2 - Delta S`, com `F' = E A'` e `A' = 2r`:

```text
R  = F^2 - Delta S
R' = 2 F F' - Delta' S - Delta S'
   = 4 r E F - Delta' S - 2 r Delta
```

porque `S' = 2r`.

As duas condições viram

```text
(1)   Delta S = F^2                      (de R = 0)
(2)   4 r E F = Delta' S + 2 r Delta     (de R' = 0)
```

Substituindo `S = F^2 / Delta` em (2) e multiplicando por `Delta`:

```text
4 r E F Delta = Delta' F^2 + 2 r Delta^2
```

Com `F = E A - a L`, isso é a quadrática anunciada:

```text
4 Delta r A E^2 - 4 Delta r a L E - Delta' (E A - aL)^2 - 2 Delta^2 r = 0
```

Expandindo `(E A - a L)^2 = A^2 E^2 - 2 A a L E + a^2 L^2`, os coeficientes ficam explícitos:

```text
alfa = 4 * Delta * r * A - Delta' * A^2
beta = -4 * Delta * r * a * L + 2 * Delta' * A * a * L
gama = -Delta' * a^2 * L^2 - 2 * r * Delta^2
```

Resolvida a quadrática, sai `Q` de volta de `R = 0`:

```text
Q = (E A - aL)^2 / Delta - (L - aE)^2 - r^2
```

O ponto central é que `E` e `Q` dependem de um único parâmetro, `r`. A família de órbitas esféricas é uma curva no plano `(E, Q)`, e cada ponto dela é uma órbita de raio fixo com latitude oscilando.

Para `a = 0.9` e `L = 2.0`, o horizonte está em `r+ = 1.4358899`. O ramo fisicamente relevante começa logo acima disso e vai até onde a quadrática tiver raiz real.

## Segunda derivada e estabilidade

Derivando `R'` outra vez:

```text
R'' = 4 E F + 8 r^2 E^2 - 2 S - 4 r Delta' - 2 Delta
```

Para classificar o ramo, o argumento é o de sempre em potencial efetivo. Como `(dr/dlambda)^2 = R`, um ponto de retorno duplo com `R'' < 0` é um máximo local de `R`: perturbar o raio devolve a partícula para perto de `r0` e a órbita é estável. Um `R'' > 0` é um mínimo de `R`, a perturbação cresce e a órbita é instável. O ponto `R'' = 0` é a marginal, o análogo da ISCO para esta família.

**Correção de convenção.** O enunciado da tarefa pedia `R'' < 0` como instável. A conta mostra o contrário, e o limite de Schwarzschild decide sem ambiguidade. Em `a = 0` e `L = 4`, os dois pontos notáveis são `r = 4`, onde o potencial efetivo tem máximo (órbita instável, `E = 1`), e `r = 12`, onde tem mínimo (órbita estável). A fórmula dá exatamente

```text
r = 4    R'' = +16     instável
r = 12   R'' = -16     estável
```

Então `R'' < 0` é o ramo estável e `R'' > 0` é o instável. A figura e os testes usam essa convenção, que também é a que `mapa_fases.py` já usa para as curvas de Schwarzschild: estável em traço contínuo, instável em traço pontilhado ou tracejado. A curva que faz a fronteira inferior da banda ligada, e que confirma `E = 0.956903` em `Q = 9.6557886232`, é a de `R'' < 0`, o ramo estável.

## O limite a = 0 como teste da quadrática

Em `a = 0` a quadrática perde os termos de spin:

```text
4 Delta r^3 E^2 - Delta' r^4 E^2 - 2 r Delta^2 = 0
```

Isolando:

```text
E^2 = 2 Delta^2 / (r^2 (4 Delta - r Delta'))
    = (r - 2)^2 / (r (r - 3))
```

que é exatamente

```text
V_eff(r) = (1 - 2/r)(1 + L^2/r^2)     com     L^2 = r^2 / (r - 3)
```

como era esperado para a órbita circular em Schwarzschild. E o Carter sai analiticamente em zero:

```text
Q = E^2 r^4 / Delta - L^2 - r^2
  = r^2 / (r - 3) - L^2
  = 0     quando L^2 = r^2 / (r - 3)
```

Ou seja, em `a = 0` a família inteira colapsa sobre a linha `Q = 0` e reproduz o mapa equatorial.

A checagem numérica usa `L = 4.0` e 400 raios entre 3.05 e 60:

```text
erro máximo |E - sqrt(V_eff)| = 1.02e-14
erro médio                    = 1.08e-16
E(r = 4)  = 1.0000000000    Q = 0    R'' = +16    instável
E(r = 12) = 0.9622504486    Q = 0    R'' = -16    estável
```

`E(r = 12) = sqrt(25/27) = 0.9622504` é o mínimo do potencial efetivo para `L = 4`, e `E(r = 4) = 1` é o máximo. O teste `test_limite_a0_contra_v_eff` cobre isso.

## Estrutura da curva no plano (E, Q)

A curva tem dois pontos especiais, ambos calculados por bisseção em `r`:

```text
ápice   (R'' = 0)             r = 2.610675   E = 0.8674224   Q = 1.3391016
fold    (discriminante = 0)   r = 2.210398   E = 1.0243256   Q = 6.7170736
fold perto do horizonte       r = 1.639239   E = 0.6361707   Q = -3.8994777
```

O ápice é o ponto onde os dois ramos se encontram e a estabilidade troca de sinal. Abaixo de `Q = 1.3391` não existe órbita esférica com `Q >= 0` nesta fatia, e por isso não existe banda ligada: o mapa confirma, as colunas com `Q <= 1.30` não têm nenhum ponto `ligada`.

O fold de `r = 2.210398` é onde o discriminante da quadrática zera e as duas raízes de `E` se juntam. É ali que o ramo instável da janela do mapa termina, um pouco acima da linha `E = 1`.

Cada ramo faz um papel diferente:

- **ramo estável (`R'' < 0`)**: borda de baixo da banda ligada. É onde a ilha de movimento permitido nasce quando `E` sobe, o análogo da órbita circular estável.
- **ramo instável (`R'' > 0`)**: borda de cima, enquanto ela estiver abaixo de `E = 1`. O ramo cruza `E = 1` em `Q = 5.815`. Acima disso a borda de cima da banda passa a ser a própria linha `E = 1`, onde o infinito vira permitido, e o ramo instável passa a fechar a faixa escapante pelo alto.

A tabela abaixo compara as duas bordas analíticas com as transições do mapa, obtidas com uma varredura fina de 5001 valores de `E` por coluna de `Q`:

```text
Q        E_est      E_inst     largura    mapa_baixo   mapa_alto
1.40     0.869223   0.869322   0.00010    0.869225     0.869325
1.60     0.874767   0.875661   0.00089    0.874775     0.875675
2.00     0.884660   0.888354   0.00369    0.884675     0.888375
3.00     0.904248   0.919371   0.01512    0.904225     0.919375
4.00     0.918597   0.949137   0.03054    0.918575     0.949125
5.00     0.929422   0.977709   0.04829    0.929425     0.977725
5.60     0.934699   0.994329   0.05963    0.934675     0.994325
6.00     0.937817   1.005083   0.06727    0.937825     0.999975
9.6558   0.956902   fora        -          0.956925     0.999975
20.00    0.977118   fora        -          0.977125     0.999975
```

Em `Q = 6` a borda de cima do mapa é `E = 1` e não `1.005083`, porque a partir de `Q = 5.815` a faixa escapante se abre entre a linha `E = 1` e o ramo instável. A transição `escapante` para `capturada` nesse caso fica em `1.005225`, contra `1.005083` da curva analítica, uma diferença de `1.4e-4`.

A banda cresce com `Q`: tem `1.0e-4` de largura em `Q = 1.4`, `3.7e-3` em `Q = 2`, `3.1e-2` em `Q = 4` e `6.7e-2` em `Q = 6`.

## O ponto de controle

O ponto integrado por Christoffel em `kerr_geodesics.py` tem

```text
a = 0.9    E = 0.9571170199    L = 1.9988020352    Q = 9.6557886232
```

Avaliando a separatriz estável em `Q = 9.6557886232`:

```text
r da órbita esférica    10.821267
E da separatriz          0.9569024967
R'' da separatriz        -16.104
distância em E           +0.0002145
classificação do ponto   ligada
```

O valor `0.956903` do enunciado é confirmado. O ponto integrado está `0.00021` acima da curva, do lado ligada, como esperado. Se a curva for avaliada no `L` exato do controle, `1.9988020352`, ela desce para `0.9568835` e a distância sobe para `0.0002336`. A sensibilidade a `L` é pequena mas medível: variar `L` em `0.0012` desloca a curva em `1.9e-5`.

## Validação contra a fronteira numérica do mapa

A validação usa a grade 401 por 401 do mapa, com `E` de 0.80 a 1.05 e `Q` de 0 a 20, passo `0.000625` em `E`. Para cada coluna de `Q`, a rotina procura o par de pontos vizinhos onde o rótulo muda de `capturada` para `ligada`, toma o `E` do meio e compara com a interpolação da curva analítica.

```text
colunas com transição                    370 de 401
erro máximo em E                         3.1185e-4   (0.499 passo de grade)
mediana do erro                          1.4817e-4   (0.237 passo)
percentil 95 do erro                     2.9426e-4   (0.471 passo)
```

O erro máximo é metade de um passo da grade, que é o máximo que a discretização permite: a fronteira numérica só é conhecida até o ponto médio entre dois nós vizinhos. O erro é, portanto, compatível com a resolução, e não sobra resíduo sistemático.

A borda de cima, comparada com o ramo instável, dá

```text
colunas com transição                    86
erro máximo em E                         3.0878e-4   (0.494 passo)
mediana do erro                          1.4667e-4   (0.235 passo)
percentil 95 do erro                     2.8244e-4
```

As 31 colunas sem transição têm explicação medida:

- 27 têm `Q <= 1.30`, abaixo do ápice `Q = 1.3391`, onde a banda não existe;
- 4 ficam logo acima do ápice, em `Q = 1.35`, `1.40`, `1.45` e `1.50`, onde a largura da banda é `7e-6`, `9.9e-5`, `2.45e-4` e `4.29e-4`, todas menores que o passo `6.25e-4` da grade. Nenhum nó da grade cai dentro da banda, então o rótulo pula direto de `capturada` para `capturada`.

Uma ressalva importante: o mapa e a curva saem da mesma função `R(r)`. A concordância acima testa a implementação, ou seja, que o classificador de raízes encontra exatamente os pontos onde `R` tem raiz dupla. Ela não é uma verificação independente da física. As duas verificações independentes são o limite `a = 0`, que reproduz `sqrt(V_eff)` com erro de `1e-14`, e o ponto de controle, que foi integrado pelas equações de Christoffel completas, sem usar `R`.

## A figura

`figuras/mapa_fases_q_a09_L2_separatriz.png` mostra o mapa da quinta rodada com a curva analítica por cima:

- curva branca contínua: ramo estável, `R'' < 0`, a borda de baixo da banda;
- curva branca tracejada: ramo instável, `R'' > 0`, a borda de cima enquanto ela existe;
- círculo branco no ápice, `E = 0.8674` e `Q = 1.3391`;
- losango branco no fold, `E = 1.0243` e `Q = 6.7171`;
- estrela branca no ponto de controle;
- recorte no canto superior esquerdo com `E` de 0.9565 a 0.9575 e `Q` de 9.60 a 9.70, calculado em grade fina de 161 por 161 pontos, onde se vê a estrela ligeiramente à direita da curva e dentro da zona azul.

## Limitações

- A derivação vale para órbitas esféricas exatas, com raio constante. Ela não descreve órbitas com excursão radial, como as de zoom e whirl.
- A separação por `R''` é local. Perto do ápice, onde `R''` passa por zero, a distinção entre estável e instável perde sentido numérico e a banda tem largura menor que a grade do mapa.
- A fatia tem `L` fixo. A separatriz de um mapa com outro `L` é outra curva, e o procedimento é o mesmo.
- A curvatura de `Q` em relação a `L` é pequena aqui, mas não é nula: o valor exato do `L` do controle muda a curva na quinta casa decimal.
- O fundo é fixo. Não há radiação gravitacional, self force nem backreaction.
- `Q < 0` fica fora da janela do mapa e fora da curva mostrada. Para os valores de `E` desta família, `Theta` não tem região permitida em `theta` quando `Q < 0`, como o próprio código de `Theta` confirma.
- A curva descreve a fronteira de existência da ilha de movimento permitido. Ela não diz nada sobre a estabilidade da órbita em `theta`, que é sempre oscilatória em torno do equador nesta fatia, com `Theta(pi/2) = Q > 0`.

## Como reproduzir

```bash
cd /opt/data/projetos/fisica/geodesicas
.venv/bin/python separatriz.py
.venv/bin/python -m unittest -v
```

`separatriz.py` imprime o ápice, os folds, os resíduos, o ponto de controle, o limite `a = 0`, as estatísticas da fronteira e grava `resultados_separatriz.json`. A suíte tem 34 testes, incluindo 8 novos para a separatriz.
