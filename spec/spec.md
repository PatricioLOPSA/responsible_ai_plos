# Spec: CAS vs IHD Miami plots on GRCh38

Written for an independent coding agent re-implementing this analysis from scratch.

## Goal

Compare GWAS signals for coronary atherosclerosis (CAS) and chronic ischaemic heart disease (IHD) in a Miami plot (CAS up, IHD mirrored down). The two studies are on different genome builds, so CAS must first be lifted from GRCh37 to GRCh38.

## Inputs

All paths are relative to the repository root. Inputs are read-only; do not modify them.

| File | Study | Assembly | Filter already applied |
|---|---|---|---|
| `OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz` | GCST90043957, 789,729 variants | **GRCh37 (hg19)** | p < 0.05 |
| `OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz` | GCST90473543 | **GRCh38 (hg38)** | p < 0.01 |
| `OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz` | UCSC chain, hg19 to hg38 | | |

- Both GWAS files are tab-separated with a header. Columns used: `chromosome`, `base_pair_location` (1-based), `p_value`. CAS also has `variant_id`, alleles, effect sizes and other columns, which must be preserved.
- Chromosome labels have no `chr` prefix (`1`..`22`).
- Required tool: UCSC `liftOver` (on PATH). The chain file carries a UCSC licence (non-commercial use); keep its README with it.

## Step 1: Lift CAS to GRCh38

Requirements:
- Convert every CAS variant with UCSC liftOver and the chain above, treating each variant as a single base.
- Respect coordinate conventions: GWAS positions are 1-based; liftOver BED input is 0-based half-open (`start = pos - 1`, `end = pos`). Output position is the BED `end`. Add and remove the `chr` prefix as needed so output labels match the input style.
- Keep every original CAS column and row order. Replace only `chromosome` and `base_pair_location` with the lifted values. Rows that fail to lift are removed from the main table.
- Ask for the strand with each record so minus-strand mappings can be counted.
- Write unmapped variants to a BED file with their **original GRCh37** coordinates, a row identifier, and the liftOver failure reason.
- Report counts of input, mapped and unmapped variants. Expected: 789,729 input, 789,357 mapped, 372 unmapped (all "Deleted in new").
- Provide the conversion as reusable code in `code/`, run by a simple shell script, with short Python scripts for preparation and post-processing.

Outputs:
- `task3/CAS_GRCh38.tsv.gz`: lifted CAS table (derived; not committed, listed in `.gitignore`).
- `task3/CAS_unmapped.bed`: unmapped variants (derived; not committed).

## Step 2: Miami plots

Plot `task3/CAS_GRCh38.tsv.gz` (top) against the original IHD file (bottom, mirrored). Produce two figures:

| Output | Content |
|---|---|
| `task3/miami_grch38.png` | Chromosomes 1-22 laid end to end |
| `task3/miami_grch38_chr19.png` | Chromosome 19 only, x-axis in Mb |

Requirements:
- y-axis is -log10(p_value); the bottom half is plotted as negative values with absolute-value tick labels. Drop rows with missing p or p <= 0.
- Both halves share one x-axis, so equal positions line up. Use the largest observed position per chromosome as its length.
- Genome-wide view: alternate two shades per chromosome, label ticks with chromosome numbers, show a small gap between chromosomes.
- Draw dashed lines at genome-wide significance, p = 5e-8, in both halves.
- Label each half with the study name, assembly and its filter threshold; title the figure with the assembly.
- Add a footnote stating that CAS was lifted from GRCh37 to GRCh38, that unmapped variants and alt-contig hits are excluded, and that the inputs are pre-filtered (so the two halves have different floors: CAS -log10 p >= 1.3, IHD >= 2).
- Use colour-blind-safe colours (blue for CAS, orange for IHD). Save at 200 dpi.
- Plotting code goes in `code/`, reusing nothing from the outputs of other tasks.

## Expected behaviour

- After lifting, CAS and IHD peaks at shared loci should coincide. For example, on chromosome 19 both peak near 45 Mb; without the lift, CAS sits about 0.4-0.5 Mb away.
- Strong shared signals appear on chromosomes 6 and 9, and on chromosome 19 near 11, 17.7, 41.5 and 45 Mb.

## Limitations

- **Alleles are not flipped.** 795 CAS variants mapped to the minus strand of GRCh38. Their positions are correct, but `effect_allele` and `other_allele` still describe the GRCh37 strand and would need complementing before allele-level harmonisation or effect comparison.
- **Alt contigs.** 91 variants moved to a different chromosome or contig, mostly alt contigs (for example `7_KI270803v1_alt`, 79 variants). Plots keep only chromosomes 1-22, so these are dropped; X, Y and MT are not plotted.
- **Positions only.** liftOver does not check alleles against the GRCh38 reference, and variants are treated as single bases, so indels are not lifted as ranges.
- **Unreliable regions.** Positions in or near centromeres, heterochromatin and segmental duplications (for example chromosome 9, about 40-47 and 66-71 Mb) may be unmappable or wrongly placed. Chromosome 19 has a real empty stretch at about 24.5-27.5 Mb (centromere) in both GWAS files; it is not an error.
- **Output order.** The lifted table keeps input row order and is not re-sorted by position.
- **Filtered inputs.** The files are subsets of the full summary statistics, so absence of a variant does not mean no association.
- **Build assumption.** The assembly labels come from the dataset documentation, not from a check of the data. Only IHD being GRCh38 and CAS being GRCh37 is assumed here.
