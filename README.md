# Human KRAS signatures of Klomp et al. 2024, converted to mouse gene sets

This repository converts the human KRAS and ERK gene signatures published by
Klomp et al. (*Science* 2024, [doi:10.1126/science.adk0775](https://doi.org/10.1126/science.adk0775))
to mouse genes, as a GMT file ready for gene set enrichment analysis (GSEA) of
mouse data.

This is not an official resource of the authors of the paper.

**To use the gene sets, you only need
[`results/Klomp2024_human_KRAS_signatures.v2026.2.Mm.symbols.gmt`](results/Klomp2024_human_KRAS_signatures.v2026.2.Mm.symbols.gmt).**
To regenerate it, follow the steps below.

## Gene sets

| Gene set | Human genes | Mouse genes |
|---|---|---|
| `KLOMP_HUMAN_PDAC_KRAS_UP` | 200 | 191 |
| `KLOMP_HUMAN_PDAC_KRAS_DN` | 200 | 194 |
| `KLOMP_HUMAN_PDAC_KRAS_ERK_UP` | 278 | 270 |
| `KLOMP_HUMAN_PDAC_KRAS_ERK_DN` | 308 | 303 |
| `KLOMP_HUMAN_MEDRANK_KRAS_ERK_UP` | 200 | 194 |
| `KLOMP_HUMAN_MEDRANK_KRAS_ERK_DN` | 200 | 194 |
| `KLOMP_HUMAN_PDAC_KRAS_IKRAS_UP` | 40 | 40 |
| `KLOMP_HUMAN_PDAC_KRAS_IKRAS_DN` | 26 | 26 |

- **UP**: KRAS-dependent genes. Their expression goes *down* when KRAS is suppressed.
- **DN**: KRAS-inhibited genes. Their expression goes *up* when KRAS is suppressed.

So in a comparison of KRAS off versus KRAS on, the expected enrichment score is
negative for UP and positive for DN.

| Signature | Definition | Source |
|---|---|---|
| `PDAC_KRAS` | Eight human pancreatic cancer cell lines, KRAS siRNA for 24 h: FDR < 0.05 and \|log2FC\| > 0.5 (677 UP, 1,051 DN), then the top 200 of each | Data S1 |
| `PDAC_KRAS_ERK` | Genes changed by both KRAS siRNA and ERK inhibitor | Data S4 |
| `MEDRANK_KRAS_ERK` | Top 200 by median rank of log2FC across KRAS siRNA, ERK inhibitor and KRAS inhibitor | Data S4 |
| `PDAC_KRAS_IKRAS` | Genes changed in all three KRAS-loss experiments: KRAS siRNA in human cell lines, KRAS inhibitor in human tumors grown in mice, and *Kras* switched off in the mouse iKras tumors | Data S4 |

## Regenerate the files

### 1. Install R and the packages

Made with R 4.5.3, babelgene 22.9 and readxl 1.5.0.

```bash
Rscript -e 'install.packages(c("babelgene", "readxl"), repos = "https://cloud.r-project.org")'
```

The ortholog table is inside the babelgene package, so another version of
babelgene can give slightly different genes.

### 2. Get the input files

The two files from the paper are under copyright and are not included here.
Download the supplementary data (Data S1 to S13) from the
[article page](https://www.science.org/doi/10.1126/science.adk0775), under
"Supplementary Materials", and copy these two files into `data/`:

- `science.adk0775_data_s1.csv`
- `science.adk0775_data_s4.xlsx`

Do not open and save them in Excel first: this can change gene names.

The third file, `Mouse_Ensembl_Gene_ID_MSigDB.v2026.2.Mm.chip`, is already in
`data/` ([original](https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/mouse/Mouse_Ensembl_Gene_ID_MSigDB.v2026.2.Mm.chip)).

### 3. Run the script

From the repository folder:

```bash
Rscript code/make_human_KRAS_signatures_mouse_gmt.R
```

This uses MSigDB chip version 2026.2. The script stops if an input file is missing and warns if one differs from the
file used originally. It rewrites the files in `results/`; with the same inputs
and babelgene version, `git status` should show no change.

### Use another MSigDB version

The mouse gene symbols come from the MSigDB chip file. Choose the version of the
MSigDB gene sets you use in your GSEA. For example, for version 2025.1:

1. Download `Mouse_Ensembl_Gene_ID_MSigDB.v2025.1.Mm.chip` from
   `https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/mouse/` into `data/`.
2. Give the version to the script:

```bash
Rscript code/make_human_KRAS_signatures_mouse_gmt.R 2025.1
```

In RStudio, change `defaultChipVersion` at the top of the script instead.

The version is part of the output file names, so results from other versions are
not overwritten. The script lists any mouse gene that is not in the chip; such
genes keep their babelgene symbol. Only the mouse symbols depend on the chip: the
human genes and their orthologs do not change.

## Results

| File in `results/` | Content |
|---|---|
| `Klomp2024_human_KRAS_signatures.v2026.2.Mm.symbols.gmt` | Mouse gene sets, for GSEA |
| `Klomp2024_human_KRAS_signatures.Hs.symbols.gmt` | Original human gene sets |
| `human_to_mouse_genes.v2026.2.Mm.csv` | Each human gene, its mouse ortholog, and the number of databases supporting the pair (`support_n`) |
| `human_to_mouse_summary.v2026.2.Mm.csv` | Number of genes kept in each set |

## Human to mouse conversion

1. Each human gene is looked up in babelgene by its Ensembl ID, or by its symbol
   if the ID is not found.
2. The best-supported mouse ortholog is kept. Genes without one are left out.
3. Mouse gene symbols are those of the MSigDB chip (v2026.2.Mm by default), to
   match its mouse gene sets.

## Notes

- The paper does not say how the top 200 genes of `PDAC_KRAS` were ranked. They
  are ranked by log2FC here, so a few genes may differ from the authors' list.
- `PDAC_KRAS_ERK_DN` has 308 genes in Data S4, while the text of the paper gives 307.
- `PDAC_KRAS_IKRAS` is partly based on mouse tumors, unlike the other three
  signatures. It is also small, so GSEA has less power with it.
- *Kras* itself is in `PDAC_KRAS_UP`, because it was the target of the siRNA.
- A few human genes have no symbol in the source files. They are absent from the
  human GMT, but are listed by Ensembl ID in
  `human_to_mouse_genes.v2026.2.Mm.csv`.

## Sources and citation

Please cite the original paper when using these gene sets:

> Klomp JA, Klomp JE, Stalnecker CA, et al. Defining the KRAS- and ERK-dependent
> transcriptome in KRAS-mutant cancers. *Science* 384, eadk0775 (2024).
> doi:10.1126/science.adk0775

- **MSigDB** chip file: Broad Institute and UC San Diego,
  [CC BY 4.0](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp), unmodified.
- **babelgene**: ortholog predictions compiled by the HGNC Comparison of
  Orthology Predictions (HCOP).

## Version

**1.0** (24 December 2026): first version. Eight gene sets, made with the MSigDB
v2026.2.Mm chip and babelgene 22.9.

## Author

Astrid Deschênes ([@adeschen](https://github.com/adeschen))

## Acknowledgements

The code and documentation of this repository were developed with the assistance
of [Claude](https://claude.com/claude-code) (Anthropic).

## License

The code in `code/` is under the [MIT License](LICENSE). This license does not
cover the data of Klomp et al. 2024 or the MSigDB chip file, which keep their
own terms (see above).
