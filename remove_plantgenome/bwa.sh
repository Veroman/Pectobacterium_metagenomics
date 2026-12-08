# Define Paths
BWA_EXE="/path/to/bwa-0.7.19/bwa"
potato_genome="/path/to/genome/Stuberosum_686_v6.1.fasta"
INPUT_DIR="/path/to/input"
OUTPUT_DIR="/path/to/output"

mkdir -p "$OUTPUT_DIR"

# Index the genome
$BWA index $potato_genome

#for paired-end reads
for R1 in ${INPUT_DIR}/*.R1.fastq; do
    BASE=$(basename $R1 .R1.fastq)
    R2=${INPUT_DIR}/${BASE}.R2.fastq

    echo "Processing paired-end: $BASE"
    
    $BWA mem $potato_genome $R1 $R2 > ${OUTPUT_DIR}/${BASE}.sam
  done
     
#for single-end reads

for R in ${INPUT_DIR}/*.fastq; do
    BASE=$(basename $R .fastq)
    
    echo "Processing single-end: $BASE"
    
    $BWA mem $potato_genome $R > ${OUTPUT_DIR}/${BASE}.sam
done
