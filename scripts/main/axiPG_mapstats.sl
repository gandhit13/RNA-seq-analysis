#!/bin/bash -e
#SBATCH --job-name=axiPG_mapstats
#SBATCH --account=ga02470
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=slurm-%j.out

module purge
module load SAMtools

# Paths ----
STAR_DIR=/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star
NGI_DIR=/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_2_eagle_A_B1
VCF_DIR=/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axi_PG/eagle_out   # same BAMs used for featureCounts in the main pipeline
OUT_DIR=/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/mapping_trials_filtOG_padj0.05_min10counts
OUT=$OUT_DIR/axi_PG_mapping_stats.tsv

mkdir -p $OUT_DIR

# Functions ----

# Pull a value from STAR Log.final.out
star_val () { grep "$2" "$1" | awk -F'|' '{gsub(/[ \t%]/,"",$2); print $2}'; }

# Count read pairs (primary, mapped, first mate only)
count_pairs () { samtools view -@ 8 -c -F 0x904 -f 0x40 "$1"; }

# Primary, secondary and supplementary alignment records from flagstat (tab separated)
aln_counts () {
  samtools flagstat -@ 8 "$1" | awk '
    / primary$/        {p=$1}
    / secondary$/      {s=$1}
    / supplementary$/  {u=$1}
    END {print p"\t"s"\t"u}'
}

# Header ----
echo -e "sample\tmethod\thaplotype\tinput_pairs\tunique_pairs\tmulti_pairs\tassigned_pairs\tprimary_aln\tsecondary_aln\tsupplementary_aln" > $OUT

# Loop over A and B1 STAR logs only (skips B2) ----
for log in $STAR_DIR/*AXI-PG-*_to_axi_{A,B1}_Log.final.out; do

  base=$(basename $log)
  sample=$(echo $base | grep -oE 'AXI-PG-[LO]-[0-9]+')
  hap=$(echo $base | grep -oE '_to_axi_(A|B1)_' | sed -E 's/_to_axi_|_$//g')

  echo "Processing ${sample} ${hap}"

  input=$(star_val $log "Number of input reads")

  # STAR
  uniq=$(star_val  $log "Uniquely mapped reads number")
  multi=$(star_val $log "Number of reads mapped to multiple loci")
  star_bam=$(ls $STAR_DIR/*_${sample}_to_axi_${hap}_Aligned.sortedByCoord.out.bam)
  echo -e "${sample}\tstar\t${hap}\t${input}\t${uniq}\t${multi}\t${uniq}\t$(aln_counts $star_bam)" >> $OUT

  # EAGLE-RC NGI
  ngi_bam=$(ls $NGI_DIR/*_${sample}.${hap}.ref.bam)
  echo -e "${sample}\teagle_ngi\t${hap}\t${input}\tNA\tNA\t$(count_pairs $ngi_bam)\t$(aln_counts $ngi_bam)" >> $OUT

  # EAGLE-RC VCF
  vcf_bam=$(ls $VCF_DIR/*_${sample}.${hap}.ref.ref.bam)
  echo -e "${sample}\teagle_vcf\t${hap}\t${input}\tNA\tNA\t$(count_pairs $vcf_bam)\t$(aln_counts $vcf_bam)" >> $OUT

done

echo "Done"
column -t $OUT
