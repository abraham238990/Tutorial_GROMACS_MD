<p align="center">
  <img src="images/Cabecalho.png" alt="Cabeçalho" width="100%">
</p>

# Comandos para Extração e Análise de Resultados no GROMACS

> **Guia rápido de pós-processamento de simulações de Dinâmica Molecular (MD).**
> Um passo a passo para sair da trajetória bruta (`md.xtc`) e chegar aos gráficos de RMSD, RMSF, raio de giro, SASA e muito mais.

**Autor:** Abraham Contreras

---

## Sobre este repositório

Este repositório é um **guia de consulta**: ele reúne, em um só lugar, os comandos mais usados para tratar e analisar uma simulação feita no [GROMACS](https://www.gromacs.org/).

* Não há scripts nem programas aqui. Todo o conteúdo está neste README.
* Os comandos foram feitos para serem **copiados e colados no terminal**.
* Cada comando vem com uma explicação do que ele faz, quais grupos escolher e como interpretar o resultado.

## Sumário

1. [Antes de começar](#antes-de-começar)
2. [Visão geral do fluxo](#visão-geral-do-fluxo)
3. [Tratar a trajetória](#1-tratar-a-trajetória)
4. [Análises estruturais básicas](#2-análises-estruturais-básicas)
5. [Análises de superfície e interações](#3-análises-de-superfície-e-interações)
6. [Arquivos de índice e clusterização](#4-arquivos-de-índice-e-clusterização)
7. [Gerenciar simulações](#5-gerenciar-simulações)
8. [Converter `.xvg` em `.txt`](#6-converter-xvg-em-txt)

---

## Antes de começar

### Arquivos necessários

Os comandos assumem que você está na pasta da simulação e que ela contém:

| Arquivo | O que é |
| --- | --- |
| `md.tpr` | Arquivo de entrada da simulação (estrutura, topologia e parâmetros) |
| `md.xtc` | Trajetória da simulação (as posições dos átomos ao longo do tempo) |
| `md.cpt` | Checkpoint (só é necessário para continuar ou estender a simulação) |
| `index.ndx` | Arquivo de índice com grupos personalizados (opcional, veja a [seção 4](#4-arquivos-de-índice-e-clusterização)) |

> Se os seus arquivos têm outros nomes, basta trocá-los nos comandos.

### Como escolher os grupos (seleções)

Muitas ferramentas do GROMACS **perguntam no terminal** quais átomos você quer usar, mostrando uma lista numerada. Neste guia, cada comando indica o grupo a escolher, assim: `Backbone` (4).

Em uma simulação de proteína, os grupos padrão costumam ser:

| Nº | Grupo | O que contém |
| :-: | --- | --- |
| 0 | `System` | Tudo (proteína, água e íons) |
| 1 | `Protein` | Todos os átomos da proteína |
| 3 | `C-alpha` | Apenas os carbonos alfa |
| 4 | `Backbone` | Esqueleto da cadeia principal |

> **Atenção:** os números podem mudar (por exemplo, se houver ligante ou grupos extras). Sempre confira a lista que aparece no terminal.

### Dica: responder as perguntas automaticamente

Em vez de digitar os números a cada execução, você pode enviá-los com `printf`. A ordem dos números segue a ordem das perguntas:

```bash
# 1ª pergunta: grupo de ajuste (4) | 2ª pergunta: grupo de saída (0)
printf "4\n0\n" | gmx trjconv -s md.tpr -f md_centered.xtc -o md_fit.xtc -fit rot+trans
```

### Dica: unidade de tempo

Por padrão, o GROMACS escreve o tempo em picossegundos (ps). A opção `-tu ns` converte para nanossegundos, o que deixa os gráficos mais fáceis de ler em simulações longas.

---

## Visão geral do fluxo

A trajetória bruta passa por três etapas de tratamento antes de ser analisada:

```mermaid
flowchart LR
    A["md.xtc<br>trajetória bruta"] --> B["Etapa 1<br>Remover quebras (PBC)"]
    B --> C["Etapa 2<br>Centralizar a proteína"]
    C --> D["Etapa 3<br>Alinhar (fit)"]
    D --> E["md_fit.xtc<br>pronta para análise"]
    E --> F["RMSD · RMSF · Rg<br>SASA · H-bonds · DSSP"]
```

### Resumo das análises

| Análise | Comando | Arquivo de saída | O que mostra |
| --- | --- | --- | --- |
| RMSD | `gmx rms` | `rmsd.xvg` | Se a estrutura se afasta da referência e se o sistema estabilizou |
| Raio de giro | `gmx gyrate` | `gyrate.xvg` | Compactação da proteína |
| RMSF | `gmx rmsf` | `rmsf.xvg` | Flexibilidade de cada resíduo |
| SASA | `gmx sasa` | `sasa.xvg` | Área exposta ao solvente |
| Ligações de hidrogênio | `gmx hbond` | `hbnum.xvg` | Quantas ligações de H existem ao longo do tempo |
| Distância entre grupos | `gmx pairdist` | `pairdist.xvg` | Quão próximos estão dois grupos |
| Estrutura secundária | `gmx dssp` | `dssp.xpm` | Hélices, folhas e voltas ao longo do tempo |
| Clusterização | `gmx cluster` | vários | Famílias de conformações semelhantes |

---

## 1. Tratar a trajetória

### Por que isso é necessário?

As **Condições de Contorno Periódicas** (*Periodic Boundary Conditions*, PBC) simulam um sistema infinito repetindo a caixa de simulação em todas as direções. Isso evita efeitos de borda, mas, como as moléculas se movem, o resultado bruto costuma parecer estranho:

* Proteínas "quebradas" ao cruzar a borda da caixa.
* Moléculas fora do centro, ou buracos visíveis no solvente.
* A caixa parecendo ter outra forma (por exemplo, um dodecaedro que parece um cubo inclinado).

Nada disso é erro da simulação: é só uma questão de **como as coordenadas são escritas**. Por isso, a trajetória deve ser tratada antes das análises.

### Etapa 1: remover as quebras da molécula

Reúne cada molécula inteira, sem cortes nas bordas da caixa.

```bash
gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -ur compact
```

* **Seleção de saída:** `System` (0)
* **Se houver vários monômeros ou complexos que se separam:** pode ser necessário testar `-pbc nojump` ou `-pbc cluster`.

### Etapa 2: centralizar o soluto na caixa

Coloca a proteína no centro da caixa em todos os quadros.

```bash
gmx trjconv -s md.tpr -f md_noPBC.xtc -o md_centered.xtc -center -pbc mol -ur compact
```

* **Seleção para centralizar:** `Protein` (1)
* **Seleção de saída:** `System` (0)

### Etapa 3: alinhar a trajetória (fit)

Remove a rotação e o deslocamento globais da proteína, mantendo apenas os movimentos internos.

```bash
gmx trjconv -s md.tpr -f md_centered.xtc -o md_fit.xtc -fit rot+trans
```

* **Seleção para o ajuste (fit):** `Backbone` (4)
* **Seleção de saída:** `System` (0)

> **Por que o fit é indispensável?**
> Sem o alinhamento, a rotação global da proteína durante a simulação é contada como mudança de estrutura, o que **distorce completamente o RMSD e o RMSF**.

A partir daqui, **use sempre `md_fit.xtc`** nas análises.

---

## 2. Análises estruturais básicas

### RMSD (*Root-Mean-Square Deviation*)

Mede o quanto a estrutura se afastou, em média, de uma estrutura de referência ao longo do tempo. Quando a curva chega a um **platô**, é um sinal de que o sistema se estabilizou.

```bash
gmx rms -s md.tpr -f md_fit.xtc -o rmsd.xvg -tu ns
```

* **Seleção de ajuste:** `Backbone` (4)
* **Seleção de cálculo:** `Backbone` (4)

### Raio de giro ($R_g$)

Mede o quão compacta é a proteína. Se o raio de giro **aumenta** com o tempo, a proteína pode estar perdendo a estrutura (desnovelando).

```bash
gmx gyrate -s md.tpr -f md_fit.xtc -o gyrate.xvg
```

* **Seleção:** `Protein` (1)

### RMSF (*Root-Mean-Square Fluctuation*)

Mede o quanto cada resíduo se move ao longo da simulação. Picos indicam regiões flexíveis (como alças e *loops*); valores baixos indicam regiões rígidas (como hélices e folhas).

```bash
gmx rmsf -s md.tpr -f md_fit.xtc -o rmsf.xvg -res
```

* **Seleção:** `Backbone` (4)
* A opção `-res` calcula **um valor por resíduo**, em vez de um por átomo.

#### Visualizar o RMSF em 3D (B-factor)

Grava os valores de flutuação no campo B-factor de um PDB. Assim, programas como VMD ou Chimera podem colorir a proteína por flexibilidade.

```bash
gmx rmsf -s md.tpr -f md_fit.xtc -oq rmsf_bfactor.pdb -res
```

* **Seleção:** `Protein` (1)

---

## 3. Análises de superfície e interações

### SASA (área de superfície acessível ao solvente)

Calcula a área da proteína que fica exposta ao solvente (algoritmo de Eisenhaber et al.). Gera a SASA total ao longo do tempo e a média por resíduo.

```bash
gmx sasa -f md_fit.xtc -s md.tpr -n index.ndx -o sasa.xvg -or sasa_perresidue.xvg -tu ns -pbc yes
```

> Este comando usa `-n index.ndx`. Se você ainda não criou esse arquivo, veja a [seção 4](#4-arquivos-de-índice-e-clusterização) ou remova a opção `-n`.

### Ligações de hidrogênio

Conta as ligações de hidrogênio dentro de um grupo, ou entre dois grupos, usando critérios de distância e de ângulo.

```bash
gmx hbond -f md_fit.xtc -s md.tpr -tu ns
```

* O GROMACS pergunta quais grupos usar. O número de ligações ao longo do tempo fica em `hbnum.xvg`.

### Distância entre grupos

Mede a distância entre dois grupos de átomos ao longo do tempo (por padrão, a distância mínima).

```bash
gmx pairdist -f md_fit.xtc -s md.tpr -o pairdist.xvg -tu ns
```

* O GROMACS pergunta o grupo de referência e o grupo de seleção.
* Use `-type max` para a distância máxima. Para a distância entre centros de massa, use `gmx distance`.

### Estrutura secundária (DSSP)

Mostra como as estruturas secundárias (hélices $\alpha$, folhas $\beta$ etc.) aparecem e desaparecem ao longo da trajetória.

```bash
# 1) Executar a análise DSSP
gmx dssp -f md_fit.xtc -s md.tpr -o dssp.xpm -sc scount.xvg -tu ns

# 2) Converter o mapa XPM para uma imagem vetorial (EPS)
gmx xpm2ps -f dssp.xpm -o dssp.eps -di in.m2p
```

* `dssp.xpm`: mapa de estrutura secundária por resíduo e por tempo.
* `scount.xvg`: quantidade de cada tipo de estrutura ao longo do tempo.
* O `gmx dssp` está disponível em versões recentes do GROMACS (2023 em diante).

---

## 4. Arquivos de índice e clusterização

### Criar grupos personalizados (`make_ndx`)

Permite criar grupos de resíduos, cadeias ou átomos específicos para análises direcionadas.

```bash
gmx make_ndx -f md.tpr -o index.ndx
```

Dentro do programa, digite as seleções desejadas. Exemplo:

```text
r 59-171 & 4
```

Isso seleciona o **backbone (4) dos resíduos 59 a 171**. Para salvar e sair, digite `q`.

O novo grupo aparece no fim da lista, com um número próprio. Nas análises, informe o arquivo com `-n index.ndx` e escolha esse número quando o GROMACS perguntar.

### Clusterização estrutural

Agrupa conformações parecidas da trajetória a partir de uma matriz de RMSD. É útil para encontrar as estruturas mais representativas da simulação.

```bash
gmx cluster -f md_fit.xtc -s md.tpr -cutoff 0.1 -dist -sz -ntr -clid -wcl 0 -method gromos -cl clusters.pdb
```

* **Seleção para o cálculo do RMSD:** `Backbone` (4)
* **Seleção para a estrutura de saída:** `Protein` (1)
* `-cutoff 0.1`: duas conformações entram no mesmo grupo se o RMSD entre elas for de até 0,1 nm.
* `-cl clusters.pdb`: salva a estrutura representativa de cada grupo.

---

## 5. Gerenciar simulações

| Ação | Comando |
| --- | --- |
| **Estender o tempo de simulação** (+50 ns) | `gmx convert-tpr -s md.tpr -extend 50000 -o md_ext.tpr` |
| **Continuar uma simulação interrompida** | `gmx mdrun -s md.tpr -cpi md.cpt -v -deffnm md` |
| **Continuar a extensão (novos arquivos)** | `gmx mdrun -s md_ext.tpr -cpi md.cpt -noappend -v -deffnm md_ext` |
| **Continuar a extensão (anexar aos arquivos antigos)** | `gmx mdrun -s md_ext.tpr -cpi md.cpt -v -append -deffnm md` |
| **Concatenar trajetórias** (`.xtc`) | `gmx trjcat -f md_1.xtc md_2.xtc -o trajectory_full.xtc` |

> O valor de `-extend` é dado em **picossegundos**: `50000` ps equivalem a 50 ns.

---

## 6. Converter `.xvg` em `.txt`

Os arquivos `.xvg` do GROMACS começam com linhas de cabeçalho (iniciadas por `#` e `@`). Os comandos abaixo removem esse cabeçalho e deixam só as colunas de dados, prontas para **Python**, **R** ou **GraphPad**:

```bash
# Raio de giro (tempo, Rg)
awk '!/^[#@]/ {print $1, $2}' gyrate.xvg > gyrate.txt

# RMSD (tempo, RMSD)
awk '!/^[#@]/ {print $1, $2}' rmsd.xvg > rmsd.txt

# RMSF (resíduo, RMSF)
awk '!/^[#@]/ {print $1, $2}' rmsf.xvg > rmsf.txt

# SASA (tempo, área total)
awk '!/^[#@]/ {print $1, $2}' sasa.xvg > sasa.txt

# Ligações de hidrogênio (tempo, nº de ligações, nº de pares)
awk '!/^[#@]/ {print $1, $2, $3}' hbnum.xvg > hbnum.txt
```

> Outra opção é adicionar `-xvg none` ao comando de análise: o GROMACS já grava o arquivo sem cabeçalho.

---

<p align="center">
  <img src="images/footer.png" alt="Rodapé" width="100%">
</p>
