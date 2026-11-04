
# Beet curly top virus (BCTV) — Reproducible Analysis Workflow

This repository contains datasets, scripts, and command-line workflows used for the phylogenetic, recombination, molecular evolution, molecular clock, and host-association analyses of **Beet curly top virus (BCTV)**.

The analyses were performed using multiple sequence alignment, recombination detection, phylogenetic reconstruction, recombination-aware phylogenetics, molecular clock analyses, phylogenetic signal analyses, and molecular evolution approaches.

---

## 1. Construction of datasets

### 1.1 Nucleotide alignment

Multiple sequence alignment was performed using **MAFFT v7.477** with the L-INS-i algorithm:

```bash
mafft --maxiterate 1000 --globalpair --ep 0.0 --op 1.53 \
  FL-133-o.txt > FL-133-m.fasta
```

### 1.2 Nucleotide trimming

The nucleotide alignment was trimmed using **trimAl v1.4.rev15**:

```bash
trimal -in FL-133-m.fasta \
  -automated1 \
  -out FL-133-m-t.fasta
```

### 1.3 Codon alignment

Codon-aware nucleotide alignments were generated using **TranslatorX**:

https://translatorx.co.uk

---

# 2. Recombination analyses of BCTV genomic DNA

Recombination was assessed using **Gubbins**, **3Seq**, and **GARD**.

## 2.1 Gubbins

Recombination detection was performed using **Gubbins v3.2.1**:

```bash
run_gubbins.py FL-133-m-t.fasta \
  --threads 4 \
  --min-snps 2 \
  --min-window-size 200 \
  --trimming-ratio 2.0 \
  --extensive-search
```

The recombinant regions identified by Gubbins were masked using:

```bash
mask_gubbins_aln.py \
  --aln FL-133-m-t.fasta \
  --gff FL-133-m-t.recombination_predictions.gff \
  --out FL-133.masked.fasta
```

## 2.2 3Seq

Recombination was independently assessed using **3Seq v1.7**:

```bash
./3seq \
  -f /path/to/FL-133-m-t.fasta \
  -id first \
  -L200 \
  -t1e-25
```

## 2.3 GARD

Recombination breakpoints were also inferred using **GARD** implemented in **HyPhy v2.5.58**:

```bash
hyphy gard \
  --type nucleotide \
  --alignment /path/to/FL-133-m-t.fasta \
  --output /path/to/results.json
```

---

# 3. Recombination-aware phylogenetic analysis and tanglegrams

Local phylogenetic trees were constructed for each non-recombinant region (NRR) and subsequently analyzed with **Espalier**.

## 3.1 Model selection

The best-fitting nucleotide substitution model for each NRR was identified using **ModelTest-NG v0.1.7**:

```bash
bin/modeltest-ng \
  -i NRRX-133.fasta \
  -h uigf \
  -f ef
```

## 3.2 Maximum-likelihood phylogenetic reconstruction

Maximum-likelihood trees were reconstructed using **RAxML-NG v1.0.1**. Tree searches included 50 parsimony and 50 random starting trees:

```bash
./raxml-ng \
  --msa NRRX-133.fasta \
  --model GTR+I+G4 \
  --prefix T1-NRRX \
  --threads 8 \
  --seed 129873 \
  --tree pars{50},rand{50}
```

> Replace `GTR+I+G4` with the best-fitting model identified by ModelTest-NG when appropriate.

## 3.3 Tree rooting

Maximum-likelihood trees were rooted using **MAD v2.2**:

```bash
./mad.osx \
  -m T1-NRRX.raxml.bestTree \
  -o T1-NRRX.raxml.bestTree.rooted
```

The resulting rooted tree files were renamed for use with Espalier. For example:

```text
NRR0.raxml.bestTree.rooted
→
NRR_BCTV_MLtree0.tre
```

## 3.4 Espalier

The Espalier analysis was performed in a dedicated Conda environment.

Activate the environment:

```bash
conda activate espalier
```

Navigate to the directory containing the tree files:

```bash
cd Documents/Espalier
```

Start Python:

```bash
python3
```

Import the required Espalier and DendroPy modules:

```python
from Espalier.Reconciler import Reconciler
from Espalier.RAxML import RAxMLRunner
from Espalier.ARGBuilder import ARGBuilder
from Espalier.viz import PlotTanglegrams
import dendropy
```

Specify the number of genomic regions and load the local trees:

```python
segments = 4

tree_files = [
    "NRR_BCTV_MLtree" + str(i) + ".tre"
    for i in range(segments)
]

tree0 = dendropy.Tree.get(
    file=open(tree_files[0], 'r'),
    schema="newick",
    rooting="default-rooted"
)

taxa = tree0.taxon_namespace
```

The inferred ancestral recombination graph (ARG) was visualized as a tanglegram:

```python
tanglegram_fig_name = "trueARG-tanglegram.svg"

PlotTanglegrams.plot(
    tree_files,
    tanglegram_fig_name,
    numerical_taxa_names=False
)
```

---

# 4. Inter- and intra-strain recombination

Inter- and intra-strain recombination were further evaluated using **PhiPack** and **LDhat**.

## 4.1 PhiPack

The PHI test was performed using **PhiPack v1.0**:

```bash
./Phi \
  -f FL-30-Wor-m-t.fasta \
  -p 10000 \
  -o
```

## 4.2 LDhat

Recombination parameters were estimated using **LDhat v2.2a**.

First, sequence data were converted to the LDhat format:

```bash
./convert \
  -seq FL-30-Wor-m-t-ld.fasta
```

Pairwise likelihoods were then estimated:

```bash
./pairwise \
  -seq Wor_sites.txt \
  -loc Wor_locs.txt \
  -lk Wor_new_lk30.txt
```

---

# 5. Recombination-aware phylogenetic and molecular clock analyses

## 5.1 BactDating

Recombination-aware molecular clock analyses were performed using **BactDating v1.1.1**.

The analysis was performed using the R script:

```text
Script_bactDating_Gubbins_extensive.R
```

## 5.2 treeStructure

Phylogenetic tree structure was assessed using **treeStructure v0.1.0**.

The analysis was performed using:

```text
Script_tree-structure.R
```

## 5.3 mlesky

Maximum-likelihood skyline analyses were performed using **mlesky v0.1.7**.

The analysis was performed using:

```text
Script_mleky_population_bctv.R
```

---

# 6. Host association

Phylogenetic associations between BCTV lineages and host plants were evaluated using phylogenetic signal and ancestral-state approaches.

Host states were coded as follows:

```text
0 = sugar beet
1 = tomato
2 = hemp
3 = pepper
4 = cucurbit
```

Host metadata are provided in:

```text
FL125_host_number.csv
```

## 6.1 Phylogenetic signal

Phylogenetic signal analyses were performed using the corresponding host metadata and phylogenetic trees.

## 6.2 BaTS

Bayesian Tip-association Significance testing (BaTS) was performed using **Befi-BaTS v0.1.1**:

```bash
java -jar befi-BaTS_0-1.jar \
  single \
  NRR0-125-BaTS-2000.trees \
  10000 \
  5
```

---

# 7. Molecular evolution

Molecular evolution and selection analyses were performed using **PAML** and **HyPhy**, together with analyses specifically designed for overlapping reading frames.

## 7.1 PAML

Codon-based molecular evolution analyses were performed using **PAML v4.10.6**.

## 7.2 BUSTED[S]

Gene-wide episodic diversifying selection was assessed using **BUSTED[S]** implemented in **HyPhy v2.5.58**:

```bash
hyphy busted \
  --alignment C4-u-cod-m-gl.fas \
  --srv Yes
```

## 7.3 RELAX

Changes in the strength of selection were assessed using **RELAX**:

```bash
hyphy relax \
  --alignment C4-u-cod-m-gl.fas \
  --tree T1-C4.raxml.bt.internal.terminal.tree \
  --test terminal \
  --reference internal \
  --srv Yes
```

## 7.4 OLGenie

Selection in overlapping reading frames was evaluated using **OLGenie**.

The analysis was performed in **R v4.4.2**:

```bash
perl OLGenie.pl \
  --fasta_file=V3-V2-u-cod-m-gl.fa \
  --frame=ss13 \
  --output_file=OLGenie_codon_V3-V2_results.txt \
  --verbose > V3-V2.out
```

Bootstrap support was calculated using:

```bash
./OlGenie_bootstrap.R \
  OLGenie_codon_V3-V2_results.txt \
  6 \
  10000 \
  8 \
  > V3-V2_bootstrap-out.txt
```

---

# 8. Bootstrap support for phylogenetic trees

Bootstrap support was calculated using **RAxML-NG** with 2,000 bootstrap replicates:

```bash
./raxml-ng \
  --bootstrap \
  --msa NRRX-133.fasta \
  --model GTR+I+G4 \
  --prefix T2-NRRX \
  --seed 1299883 \
  --threads 8 \
  --bs-trees 2000
```

Branch support was subsequently calculated for the best maximum-likelihood tree using transfer bootstrap expectation (TBE):

```bash
./raxml-ng \
  --support \
  --tree T1-NRRX.raxml.bestTree \
  --bs-trees T2-NRRX.raxml.bootstraps \
  --prefix T3-NRRX \
  --threads 4 \
  --bs-metric tbe
```

---

# 9. Software

The principal software packages used in this workflow include:

| Software      |   Version | Primary use                          |
| ------------- | --------: | ------------------------------------ |
| MAFFT         |     7.477 | Multiple sequence alignment          |
| trimAl        | 1.4.rev15 | Alignment trimming                   |
| TranslatorX   |         — | Codon alignment                      |
| Gubbins       |     3.2.1 | Recombination detection              |
| 3Seq          |       1.7 | Recombination detection              |
| HyPhy         |    2.5.58 | Recombination and selection analyses |
| ModelTest-NG  |     0.1.7 | Substitution model selection         |
| RAxML-NG      |     1.0.1 | Maximum-likelihood phylogenetics     |
| MAD           |       2.2 | Tree rooting                         |
| Espalier      |         — | Recombination-aware phylogenetics    |
| PhiPack       |       1.0 | Recombination testing                |
| LDhat         |      2.2a | Recombination-rate estimation        |
| BactDating    |     1.1.1 | Molecular clock analysis             |
| treeStructure |     0.1.0 | Phylogenetic structure               |
| mlesky        |     0.1.7 | Skyline analysis                     |
| Befi-BaTS     |     0.1.1 | Host-association analysis            |
| PAML          |    4.10.6 | Molecular evolution                  |
| OLGenie       |         — | Selection in overlapping genes       |

---

# 10. Reproducibility

The repository is intended to provide a reproducible record of the analyses performed in this study. Input datasets, intermediate files, analysis scripts, and output files should be organized according to the workflow described above.

Software versions, command-line parameters, random seeds, and analysis scripts are provided where available to facilitate reproduction of the results.

## Citation

Melgarejo, T. A., Chen, L. F., Macedo, M. A., Cespedes, M. K., Turini, T., Wintermantel, W. M., & Gilbertson, R. L. (2026). What a tangled web we weave: how agriculture, a polyphagous insect vector, and rampant recombination drove the emergence, evolution, and economic importance of the geminivirus beet curly top virus in western North America. Journal of Virology. https://doi.org/10.1128/jvi.00840-26

## Contact

For questions regarding the datasets, scripts, or analyses, please contact the corresponding author.
