
<p align="center">
  <img src="images/Cabecalho.png" alt="Cabeçalho" width="100%">
</p>

# Simulação de Dinâmica Molecular de uma Proteína Pequena com o GROMACS

**Autor:** Abraham Contreras*

> **Guia Passo a Passo de Preparação, Equilibração, Produção e Análise de Dinâmica Molecular (MD)**

---

## Visão Geral do Tutorial

* **Sistema Modelo:** Fator Xa (proteína envolvida na coagulação sanguínea — PDB ID: `1FJS`).
* **Software:** GROMACS 2024 (2023) e módulos Python (`nglview`, `pandas`, `mdtraj`).
* **Ferramentas Opcionais:** VMD (visualização 3D) e Xmgrace (gráficos).
* **Campo de Força e Solvente:** `CHARMM27` (*all-atom*) + água `TIP3P` em caixa dodecaédrica rômbica com NaCl `0,15 M`.

---

## 1. Preparação da Estrutura e Topologia

### Limpeza do Arquivo PDB

Antes de gerar a topologia, remova heteroátomos (`HETATM`, como águas cristalográficas e ligantes) e linhas de conectividade (`CONECT`), além de verificar resíduos ou átomos ausentes (`MISSING`):

```bash
grep -v HETATM input/1fjs.pdb > 1fjs_protein_tmp.pdb
grep -v CONECT 1fjs_protein_tmp.pdb > 1fjs_protein.pdb
grep MISSING input/1fjs.pdb

```

> *Nota:* Caso exista um ligante funcional ou água estrutural essencial no sítio ativo, eles não devem ser removidos cegamente.

### Geração da Topologia (`pdb2gmx`)

Gera o arquivo de coordenadas processado (`.gro`), a topologia do sistema (`topol.top`) e os arquivos de cadeia/restrição de posição (`.itp`):

```bash
gmx pdb2gmx -f 1fjs_protein.pdb -o 1fjs_processed.gro -water tip3p -ff "charmm27"

```

| Opção Útil | Função |
| --- | --- |
| `-water` | Define o modelo de água (`tip3p`, `spce`, `spc`, `tip4p`, etc.). |
| `-ignh` | Ignora hidrogênios do PDB original e os reconstrói conforme o campo de força. |
| `-ter` | Permite escolher interativamente os estados de protonação dos terminais N e C. |
| `-inter` | Permite definir estados de carga de resíduos ionizáveis (Glu, Asp, Lys, Arg, His) e pontes dissulfeto. |

---

## 2. Caixa de Simulação, Solvatação e Íons

### Etapa 1: Definir a Caixa de Simulação (`editconf`)

Centraliza a proteína (`-c`) em um dodecaedro rômbico (`-bt dodecahedron`), mantendo distância mínima de `1,0 nm` até a borda (`-d 1.0`) para respeitar a convenção da imagem mínima:

```bash
gmx editconf -f 1fjs_processed.gro -o 1fjs_newbox.gro -c -d 1.0 -bt dodecahedron

```

### Etapa 2: Preencher a Caixa com Água (`solvate`)

Adiciona moléculas de solvente e atualiza automaticamente a diretiva `[ molecules ]` no `topol.top`:

```bash
gmx solvate -cp 1fjs_newbox.gro -cs spc216.gro -o 1fjs_solv.gro -p topol.top

```

### Etapa 3: Neutralizar e Adicionar Íons Fisiológicos (`grompp` + `genion`)

Substitui moléculas de água (`SOL`) por íons $\text{Na}^+$ e $\text{Cl}^-$ para neutralizar a carga líquida da proteína ($-2e$) e atingir concentração de `0,15 M`:

```bash
touch ions.mdp
gmx grompp -f ions.mdp -c 1fjs_solv.gro -p topol.top -o ions.tpr
printf "SOL\n" | gmx genion -s ions.tpr -o 1fjs_solv_ions.gro -conc 0.15 -p topol.top -pname NA -nname CL -neutral

```

* **Seleção:** `SOL` (substitui apenas moléculas de solvente).
* *Atenção:* Execute o `gmx genion` apenas uma vez, pois ele altera o `topol.top` diretamente (*in-place*).

---

## 3. Minimização de Energia (EM)

Relaxa a geometria do sistema e remove choques estéricos antes de iniciar a dinâmica:

```bash
gmx grompp -f input/emin-charmm.mdp -c 1fjs_solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em -ntmpi 1 -ntomp 1

```

### Critérios de Convergência e Verificação

* **Energia Potencial ($E_{\text{pot}}$):** Deve ser negativa e da ordem de $-10^5\text{ kJ/mol}$ para proteínas solvatadas.
* **Força Máxima ($F_{\text{max}}$):** Deve convergir abaixo do limite definido no `.mdp` (`emtol = 1000.0 kJ/(mol nm)`).

```bash
# Extrair curva de energia potencial
printf "Potential\n0\n" | gmx energy -f em.edr -o potential.xvg -xvg none

```

---

## 4. Equilibração (NVT e NPT)

Durante as duas etapas de equilibração, os átomos pesados da proteína permanecem restritos (`define = -DPOSRES` no `.mdp`, referência passada via `-r`) enquanto o solvente e os íons se acomodam ao redor da estrutura.

### Fase 1: Equilibração Térmica — Ensemble NVT (100 ps)

Estabiliza a temperatura do sistema a `300 K` utilizando o termostato `V-rescale`:

```bash
gmx grompp -f input/nvt-charmm.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -ntmpi 1 -ntomp 8 -v -deffnm nvt

# Verificar estabilização da temperatura (ignorando os primeiros 20 ps)
echo "Temperature" | gmx energy -f nvt.edr -o temperature.xvg -xvg none -b 20

```

### Fase 2: Equilibração Bárica — Ensemble NPT (100 ps)

Continua a partir do checkpoint (`-t nvt.cpt`) para estabilizar a pressão (`1 bar`) e a densidade ($\approx 1000\text{–}1020\text{ kg/m}^3$) utilizando o barostato `C-rescale`:

```bash
gmx grompp -f input/npt-charmm.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -ntmpi 1 -ntomp 8 -v -deffnm npt

# Verificar pressão e densidade
echo "Pressure" | gmx energy -f npt.edr -o pressure.xvg -xvg none
echo "Density" | gmx energy -f npt.edr -o density.xvg -xvg none

```

---

## 5. Dinâmica Molecular de Produção (1 ns)

Remove as restrições de posição da proteína e coleta a trajetória produtiva a partir do estado equilibrado em NPT:

```bash
gmx grompp -f input/md-charmm.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -ntmpi 1 -ntomp 8 -v -deffnm md

```

---

## 6. Pós-Processamento e Análises da Trajetória

### Correção de PBC e Centralização (`trjconv`)

Remove quebras da proteína nas bordas da caixa e centraliza o soluto:

```bash
printf "1\n1\n" | gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc -center -pbc mol

```

* **Seleção de Centralização:** `Protein` (1)
* **Seleção de Saída:** `Protein` (1)

### Verificação da Imagem Mínima (`mindist`)

Garante que a distância entre a proteína e sua imagem periódica permaneça maior que o raio de corte de interações não ligadas (`1,2 nm`):

```bash
printf "1\n" | gmx mindist -s md.tpr -f md_center.xtc -pi -od mindist.xvg

```

### Estabilidade Estrutural (`rms` e `gyrate`)

```bash
# RMSD do Backbone em relação à estrutura minimizada/cristalográfica
printf "4\n1\n" | gmx rms -s em.tpr -f md_center.xtc -o rmsd_xray.xvg -tu ns -xvg none

# Raio de Giro (Rg) da proteína
echo "1" | gmx gyrate -f md_center.xtc -s md.tpr -o gyrate.xvg -xvg none

```

### Grupos de Índice Customizados e Ligações de Hidrogênio (`make_ndx`, `select`, `hbond`)

Divide a proteína em suas cadeias individuais (Cadeia A e Cadeia L) para quantificar ligações de hidrogênio intercadeias:

```bash
# Opção A: Via gmx make_ndx (divide a proteína por cadeias)
printf "splitch 1\nq\n" | gmx make_ndx -f nvt.tpr -o chains_make_ndx.ndx
printf "17\n18\n" | gmx hbond -f md.xtc -s md.tpr -n chains_make_ndx.ndx -num hbnum_ndx.xvg -xvg none

# Opção B: Via gmx select (seleção por molécula)
printf 'group "Protein" and mol 1\ngroup "Protein" and mol 2\n' | gmx select -s nvt.tpr -on chains_select.ndx
printf "0\n1\n" | gmx hbond -f md.xtc -s md.tpr -n chains_select.ndx -num hbnum.xvg -xvg none

```

### Relatório Reprodutível de Métodos (`report-methods`)

Gera um resumo técnico dos parâmetros físicos e algoritmos utilizados na simulação:

```bash
gmx report-methods -s md.tpr

```

---

## 7. Otimização de Desempenho (Passos de Tempo Maiores)

Para acelerar simulações mantendo a estabilidade numérica (comparação medida em 8 CPUs AMD EPYC-Milan):

| Método | Configuração `.mdp` Principal | Passo de Tempo (`dt`) | Desempenho (ns/dia) |
| --- | --- | --- | --- |
| **MD Regular** | Padrão (`constraints = h-bonds`) | `2 fs` | `26,9` |
| **Reparticionamento de Massa** | `mass-repartition-factor = 3` | `4 fs` | `52,3` |
| **Passos de Tempo Múltiplos (MTS)** | `mts = yes`, `mts-level2-forces = longrange-nonbonded` | `2 / 4 fs` | `28,3` |
| **Passos de Tempo Múltiplos (MTS)** | `mts = yes`, `mts-level2-forces = nonbonded longrange-nonbonded` | `2 / 4 fs` | `50,8` |

```bash
# Exemplo com Reparticionamento de Massa (4 fs)
gmx grompp -f input/md-mass-charmm.mdp -c npt.gro -t npt.cpt -p topol.top -o md-mass.tpr
gmx mdrun -v -deffnm md-mass -ntmpi 1 -ntomp 8

# Exemplo com Passos de Tempo Múltiplos (MTS)
gmx grompp -f input/md-mts-charmm.mdp -c npt.gro -t npt.cpt -p topol.top -o md-mts-charmm.tpr
gmx mdrun -v -deffnm md-mts-charmm -ntmpi 1 -ntomp 8

```

---

## 8. Plotagem Rápida dos Resultados em Python

Como os arquivos `.xvg` foram exportados com `-xvg none` (sem cabeçalhos `#` ou `@`), eles podem ser carregados diretamente via `pandas`:

```python
import pandas as pd

# Exemplo: Plotar RMSD ou Raio de Giro
df = pd.read_csv('rmsd_xray.xvg', sep=r'\s+', header=None, names=['time', 'RMSD'])
df.plot(x='time', y='RMSD')

```
