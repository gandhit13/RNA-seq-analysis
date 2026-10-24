#!/bin/bash -e
#SBATCH --job-name=eagle_vcf_classes
#SBATCH --account=ga02470
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G

module purge
module load SAMtools

BASE=/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf
OUT=$BASE/eagle_vcf_read_classes.tsv

# Folder containing STAR Log.final.out files for each lineage -- CHECK THESE
declare -A LOG_BASE=(
  [axg]=/nesi/nobackup/ga02470/rnaseq_map/axg
  [axp]=/nesi/nobackup/ga02470/rnaseq_map/axp
  [axi_WB]=/nesi/nobackup/ga02470/rnaseq_map/axi
  [axi_PG]=/nesi/nobackup/ga02470/rnaseq_map/axi
)

count_pairs () { samtools view -@ 8 -c -F 0x904 -f 0x40 "$1"; }
star_val    () { grep "$2" "$1" | awk -F'|' '{gsub(/[ \t%]/,"",$2); print $2}'; }

echo -e "lineage\tsample\thaplotype\tinput_pairs\tref\tunk" > $OUT

for DIR in axg axp axi_WB axi_PG; do
  for REF in $BASE/${DIR}/eagle_out/*.ref.ref.bam; do
    prefix=${REF%.ref.ref.bam}
    hap=${prefix##*.}
    sample=$(basename $REF | grep -oE '[A-Z]{3}-[A-Z]{2}-[LO]-[0-9]+')
    [[ $sample == AXP-MK* ]] && continue

    # Any STAR log for this sample (input is the same for both haplotypes)
    log=$(find ${LOG_BASE[$DIR]} -name "*${sample}*Log.final.out" | head -1)
    input=$( [[ -n $log ]] && star_val $log "Number of input reads" || echo NA )

    echo "Processing ${DIR} ${sample} ${hap} (log: ${log:-none})"
    echo -e "${DIR}\t${sample}\t${hap}\t${input}\t$(count_pairs ${prefix}.ref.ref.bam)\t$(count_pairs ${prefix}.ref.unk.bam)" >> $OUT
  done
done

column -t $OUT | head
