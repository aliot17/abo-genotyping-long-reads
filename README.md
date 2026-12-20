# ABO blood-group genotyping from phased long reads

Two small tools that type ABO alleles per haplotype from WhatsHap-haplotagged PacBio HiFi data. They were tested on the Genome in a Bottle samples HG002 and HG005.

Coursework for *Bioinformatics for Clinical Applications*, MSc Bioinformatics, FH Campus Wien, December 2026.

## Results

| Sample | Haplotype | Variants vs NG_006669.1 (ABO*A1.01) | Allele (ISBT) |
|---|---|---|---|
| HG005 | 1 | c.467C>T (18/18 reads) | ABO*A1.02 |
| HG005 | 2 | c.261delG (17/20 reads) | ABO*O.01.01 |
| HG002 | both | c.261delG (32/32 reads) | ABO*O.01.01, homozygous |

HG005 types as A1/O (blood group A); HG002 as O/O (blood group O).

## Tools

**`remap_region.sh`** pulls one region from a remote BAM, keeps the haplotype tags (`HP`, `PS`), and remaps the reads to the ABO RefSeqGene NG_006669.1 with `bwa mem -x pacbio`. Only the region is downloaded, not the whole BAM.

**`abo_cdna_pileup.py`** runs `samtools mpileup` over the seven coding exons and lists every position where at least 20% of reads differ from the reference. Variants are reported in HGVS c. numbering (substitutions, insertions and deletions), so they can be looked up directly in the ISBT allele table.

## Usage

Requires `samtools`, `bwa` and Python 3.

```bash
# Reference: ABO RefSeqGene from NCBI
curl -o NG_006669.1.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NG_006669.1&rettype=fasta"

# 1. Extract ABO from the GIAB HG005 BAM and remap it (example coordinates, GRCh37)
./remap_region.sh \
  --remote_bam https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/ChineseTrio/HG005_NA24631_son/PacBio_SequelII_CCS_11kb/HG005.SequelII.pbmm2.hs37d5.whatshap.haplotag.10x.bam \
  --sample_ID HG005 \
  --genomic_coordinates 9:136125000-136151000 \
  --region_name ABO

# 2. Split by haplotype
for h in 1 2; do
  samtools view -b -d HP:$h ABO_HG005_remapped_to_NG_006669.1.bam > hp$h.bam
  samtools index hp$h.bam
done

# 3. List coding variants per haplotype
python3 abo_cdna_pileup.py hp1.bam
python3 abo_cdna_pileup.py hp2.bam
```

`ABO_exons.bed` gives the exon coordinates on NG_006669.1, for viewing in IGV.

Author: Konstantin Zilberburg
