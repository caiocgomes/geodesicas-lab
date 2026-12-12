# Geodésicas de Schwarzschild e Kerr

Um laboratório de mecânica clássica em um fundo fixo de buraco negro. A ideia é tratar órbitas, precessão e sombra como problemas de potencial efetivo, com um verificador numérico e analítico barato.

O alvo não é resolver a equação de Einstein. O alvo é usar as métricas de Schwarzschild e Kerr como sistemas dinâmicos e testar se o código reproduz os números que a teoria já conhece.

## O problema

Em unidades `G = c = M = 1`, a métrica é

```text
ds^2 = -f(r) dt^2 + f(r)^-1 dr^2 + r^2 dΩ^2
f(r) = 1 - 2/r
```

Para uma partícula com massa, o potencial efetivo é

```text
V_eff(r) = f(r) (1 + L^2/r^2)
```

Para um fóton, é

```text
V_eff(r) = f(r) L^2/r^2
```

A dinâmica radial vem de `(dr/dλ)^2 = E^2 - V_eff(r)`. Em vez de integrar em λ, o código usa a equação de Binet em `u = 1/r`:

```text
tipo-tempo: u'' + u = M/L^2 + 3M u^2
nulo:       u'' + u = 3M u^2
```

A derivada é em relação a φ. Isso evita problemas de sinal no ponto de retorno e deixa a órbita inteira em uma integração só.

## O que o laboratório calcula

- raio da ISCO;
- raio da esfera de fótons;
- raio crítico da sombra;
- órbita tipo-tempo com precessão;
- precessão numérica contra a fórmula fraca;
- captura ou fuga de raios nulos com diferentes parâmetros de impacto;
- na segunda rodada, horizonte, ergosfera, ISCO, fótons e sombra de Kerr;
- na terceira rodada, geodésica não planar de Kerr integrada por Christoffel numérico.

## Arquivos

- `geodesicas.py`: Schwarzschild, órbitas, precessão, raios nulos e sombra.
- `kerr.py`: horizonte, ergosfera, ISCO, fótons e sombra de Kerr.
- `kerr_geodesics.py`: geodésica não planar de Kerr com Christoffel numérico.
- `animar.py`: GIF da órbita de Schwarzschild.
- `animar_kerr.py`: GIF 3D da órbita não planar de Kerr.
- `tests.py`: 15 testes de calibração, incluindo o limite `a=0` de Kerr e a conservação de E, L e Q.
- `PROMPT.md`: prompt para um LLM propor novos regimes e testes.

## Calibração

Esses valores são conhecidos e funcionam como teste de sanidade. Se o código não os reproduz, o erro é do código, não da física.

```text
ISCO:                 r = 6M
esfera de fótons:     r = 3M
sombra:               b = 3√3 M ≈ 5.196152 M
L na ISCO:            L = √12 M ≈ 3.464102 M
```

O teste `test_derivada_isco` verifica que `dV_eff/dr = 0` em `r = 6M`. O teste `test_derivada_foton` faz o mesmo para o potencial nulo em `r = 3M`.

## Resultados da primeira rodada

Órbita fraca, `r_periastro = 50M`, `L = 8M`:

```text
r_apoastro = 77.527187 M
precessão numérica = 0.334911 rad por órbita
fórmula fraca      = 0.310063 rad por órbita
erro relativo      = 8.0%
```

A fórmula fraca é de primeira ordem em `M/r`. Um erro de 8% em `r = 50M` é esperado. A órbita forte, com `r_periastro = 8M` e `L = 4M`, precessa 2.813 rad por órbita. É um regime de campo forte, não uma correção pequena.

Raios nulos:

```text
b = 5.0M  -> capturado
b = 6.0M  -> escapa
b_c = 5.196152M
```

A fronteira está entre 5.0 e 6.0, como a teoria manda.

## Segunda rodada: Kerr

Para `a = 0.9`, com `G = c = M = 1`:

```text
horizonte             r+ = 1.435890 M
ergosfera no equador  rE = 2.000000 M
ergosfera no polo     rE = 1.435890 M
velocidade angular    Ω_H = 0.313395
ISCO prograde         r = 2.320883 M
ISCO retrograde       r = 8.717352 M
fóton prograde        r = 1.557855 M
fóton retrograde      r = 3.910268 M
sombra                alpha em [-2.844, 6.832] M
sombra                beta em [-5.196, 5.196] M
```

A ISCO cai de `6M` para `2.32M` quando o spin vai de `0` a `0.9` no sentido prograde. No sentido retrógrado, sobe para `8.72M`. É o arrasto de referenciais aparecendo em um número.

A sombra é calculada pela curva crítica das órbitas esféricas de fótons, com observador no plano equatorial. Não é ray tracing. A forma de `D` para `a = 0.9` é o teste visual: o lado esquerdo achata e o contorno se desloca.

![ISCO em Kerr](figuras/kerr_isco.png)

![Sombra de Kerr](figuras/kerr_sombra.png)

## Terceira rodada: geodésica não planar

Aqui o código integra as equações de Christoffel completas em Kerr, sem reduzir ao plano equatorial. A condição inicial usa `v^r = 0` e escolhe `v^θ` pela normalização `g(v,v) = -1`. O código monitora `E`, `L` e o Carter `Q`.

Exemplo com `a = 0.9`, `E = 0.95`, `L = 2.0`, `r0 = 10M`, `θ0 = π/3`:

```text
lambda final     = 300
r                = 10.0000 até 11.7577 M
theta            = 0.5727 até 2.5688 rad
E inicial        = 0.9571170199
L inicial        = 1.9988020352
Q inicial        = 9.6557886232
erro em E        = 1.8e-13
erro em L        = 1.9e-11
erro em Q        = 4.0e-11
eventos          = nenhum horizonte, nenhuma fuga
```

A órbita é ligada, não planar e conserva as três constantes. O `r` mínimo é o ponto inicial porque a condição de largada tem `v^r = 0`.

![Órbita 3D em Kerr](figuras/kerr_orbita_3d.png)

![Projeção xy](figuras/kerr_orbita_xy.png)

Animação 3D:

![Órbita 3D animada](figuras/kerr_orbita_3d.gif)

## Figuras

Potencial efetivo:

![Potencial efetivo](figuras/potencial_efetivo.png)

Órbita com precessão:

![Órbita](figuras/orbita_precessao.png)

Animação:

![Órbita animada](figuras/orbita.gif)

Sombra e raios:

![Sombra](figuras/sombra_raios.png)

## Como rodar

```bash
cd /opt/data/projetos/fisica/geodesicas
./setup.sh
./run.sh
```

O `run.sh` roda os testes, gera `resultados.json`, `resultados_kerr.json`, salva as figuras e recria o GIF. Para rodar só o cálculo de Schwarzschild:

```bash
.venv/bin/python geodesicas.py
```

Para rodar só Kerr equatorial:

```bash
.venv/bin/python kerr.py
```

Para rodar a geodésica não planar:

```bash
.venv/bin/python kerr_geodesics.py
```

Para rodar só os testes:

```bash
.venv/bin/python -m unittest -v
```

## Critério de refutação

O laboratório é uma máquina de testes, não uma máquina de respostas.

- Se um valor conhecido não aparece dentro da tolerância, o código está errado.
- Se uma órbita fraca não converge para a fórmula de precessão dentro de 10%, há erro de integração ou de interpretação.
- Se um raio com `b < b_c` escapa, a integração está errada.
- Se um raio com `b > b_c` é capturado, a integração está errada.
- Se a órbita não fecha depois de muitas voltas, ela pode ser genuinamente não periódica. Não force a conclusão de que é erro.

Sobreviver a um teste não prova uma conjectura. Só mostra que o código e a física são consistentes naquele ponto.

## O que o LLM faz

O LLM é útil para:

- propor novos regimes e aproximações;
- escrever código de integração e de análise;
- sugerir extensões como Kerr, arrasto de referenciais e lentes;
- comparar a intuição newtoniana com o resultado relativistico;
- transformar os resultados em explicação.

O LLM não é o juiz. O teste é o integrador, o valor conhecido e a comparação com a fórmula analítica.

## Próximos passos

1. **Zoom-whirl**: órbitas que se aproximam muito da ISCO e dão voltas rápidas antes de voltar.
2. **Lentes**: deflexão da luz, anel de fótons e imagem de um disco fino.
3. **Ringdown**: perturbações como osciladores amortecidos e modos quase-normais.
4. **Binárias**: problema de poucos corpos pós-newtoniano e ressonâncias.
5. **Classificação**: varrer famílias de `(E, L, Q)` e separar órbitas ligadas, plunging e escapantes.

Kerr não planar já entrou. O próximo salto é usar a mesma integração para varrer o espaço de parâmetros e encontrar transições.

## Limitações

- O fundo é fixo. Não há backreaction, radiação gravitacional nem self-force.
- Kerr equatorial usa fórmulas para ISCO, fótons e sombra. A geodésica não planar usa Christoffel numérico.
- A geodésica não planar é um exemplo, não uma classificação de famílias.
- A integração de Schwarzschild é em φ, não em tempo próprio. Para órbitas que cruzam o horizonte, a coordenada φ deixa de ser boa.
- O GIF é uma visualização, não uma prova de estabilidade.
- A fórmula de precessão usada é de primeira ordem. Em campo forte, ela não vale.
