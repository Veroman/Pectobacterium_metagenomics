# Define Paths
BWA_OUT="/path/to/bwamem-output"
SAMTOOLS_OUT="/path/to/samtools-output"

mkdir -p $SAMTOOLS_OUT

# Load samtools on the cluster
module load samtools/1.18

# Go to the samtools output folder
cd $SAMTOOLS_OUT

#1. Convert SAM to BAM and sort

# Loop over every SAM file made by bwa
for i in $BWA_OUT/*.sam; do \
# Get the sample name by removing the .sam ending
N=$(basename $i .sam); \
# Sort by position and save as BAM
samtools sort $i -O bam -o $N.bam; done

#2. Keep only the unmapped reads
# Loop over every sorted BAM file
for i in *.bam; do \
N=$(basename $i .bam); \
# Keep reads that did NOT map to potato (-f 4 = read unmapped)
# For paired-end samples, use -f 12 -F 256 instead (both reads of the pair unmapped, no secondary alignments)
samtools view -b -f 4 $i -o $N.unmapped.bam; done

#3. Sort unmapped reads
# Loop over every unmapped BAM file
for i in *.unmapped.bam; do \
N=$(basename $i .unmapped.bam); \
# Sort by read name (-n) so read pairs sit next to each other
samtools sort $i -n -o $N.sorted.bam; done

#4. convert BAM to Fastq files
# Loop over every name-sorted BAM file
for i in *.sorted.bam; do \
N=$(basename $i .sorted.bam); \
# Write the unmapped reads to a FASTQ file
# For paired-end samples, use instead:
# samtools fastq -1 $N.nonpotato.R1.fastq -2 $N.nonpotato.R2.fastq -0 /dev/null -s /dev/null $i
samtools fastq $i > $N.nonpotato.fastq; done
