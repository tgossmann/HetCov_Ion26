# Bash commands for Ion et al 

# PCA: example for pcangsd
```
angsd -GL 2 -out genolikeIntermedius_down1_ALL_snp4 -nThreads 10 -doGlf 2 -doMajorMinor 1 -SNP_pval 1e-4 -doMaf 1  -bam Intermedius_down1_ALL_snp4.filelist

pcangsd --beagle genolikeIntermedius_down1_ALL_snp4.beagle.gz --out outputIntermedius_down1_ALL_snp4 -t 24
```
# NGSadmix example
```
for K in {1..6}; do
    for i in {1..10}; do
    SEED=$((RANDOM))
        NGSadmix -likes genolikeIntermedius_down10_ALL.beagle.gz -K $K -seed $SEED  -o /vol/storage/project_BAM/Intermedius_downsampled_ALL/angsd_10_inter/admixture/K_${K}_run_${i}_inter10 -P 24
    done
done
```
# Coverage with samtools depth
```
# Set input and output paths

BAM_DIR="/vol/storage/project_BAM/Intermedius/Intermed_downsampled_20"      

OUTPUT_FILE="/vol/storage/project_BAM/Intermedius/coverage_chr1/coverage_inter_20_with_depth.txt"


# Set CSV header

echo "filename,average_depth" > "$OUTPUT_FILE"


# Loop through the BAM files

for file in "$BAM_DIR"/*.bam; do


# Get name for CSV column


    fname=$(basename "$file")

    echo "Processing: $fname"

    # -a: Include all positions (including zero depth)

    avg=$(samtools depth -a -@ 20 "$file" | awk '{sum+=$3} END {print sum/NR}')

    # Append the filename and result to the CSV

    echo "$fname,$avg" >> "$OUTPUT_FILE"

done
 
echo "Finished! Ressults are in: $OUTPUT_FILE"
```
# Coverage with samtools idxstats
```
# Set input and output paths

input_dir="/vol/storage/project_BAM/Intermedius/Intermed_downsampled_25"
output_file="/vol/storage/project_BAM/Europe10/idxstats_results/idxstats_25/coverage_Intermedius_25.csv"


# Create output file

echo "sample,most_frequent_read_length,mean_coverage" > "$output_file"


# Loop through BAM files

for bam in "$input_dir"/*.bam; do
    base=$(basename "$bam" .bam)

    echo "Processing $bam ..."
    

# Compute read length from first 1000 reads

    read_len=$(samtools view "$bam" | head -n 1000 | \
        awk '{if($10 != "*") print length($10)}' | \
        sort | uniq -c | sort -nr | head -n1 | awk '{print $2}')

    echo "Most frequent read length: $read_len"

    mean_cov=$(samtools idxstats "$bam" | \
        awk -v rl="$read_len" -F'\t' ' 
            NR>1 {total_mapped += $3; total_length += $2} 
            END {if(total_length>0) print (total_mapped*rl)/total_length}'
    )

# Save output to CSV file

    echo "$base,$read_len,$mean_cov" >> "$output_file"

    echo "→ Genome-wide mean coverage: $mean_cov"
done
```
# Downsampling
```

# Fraction to downsample (e.g., 0.1 = 10%)

fraction=0.01


# Define input file

filelist="/vol/storage/project_BAM/ExtraEur/EurExtra.filelist"


# Define output file

outdir="/vol/storage/project_BAM/ExtraEur/ExtraEur_downsampled_1"

# Loop over each file

while read -r bam_file; do
    echo "Downsampling $bam_file ..." >&2
    
    
    # Extract base filename (without path)
   
    base=$(basename "$bam_file" .bam)
    
    
    # Output path
    
    out_bam="$outdir/${base}.downsampled.bam"
    
  
    # Reduce coverage of data
   
    samtools view -@ 8 -s "$fraction" -b "$bam_file" > "$out_bam"

done < "$filelist"
```
# Extract log-files from NGSadmix for Evanno Method
```
# Set input and output paths

indir="/vol/storage/bam_angsd/admixture711"
outfile="/vol/storage/project_BAM/Intermedius_downsampled_ALL/angsd_10_inter/likelihood/likelihood_results_711.txt"


# Output file

> "$outfile"


# Set K values

for K in $(ls "$indir"/K_*_run_*.log | sed -E 's/.*K_([0-9]+)_run_.*/\1/' | sort -n | uniq)
do
    likes=()
    
    #=============
    # Collect all runs for a specific K (e.g. K = 2)
    #=============
    for f in "$indir"/K_${K}_run_*.log; do
        like=$(grep "best like=" "$f" | sed -E 's/.*best like=([-0-9\.]+).*/\1/')
        likes+=("$like")
    done

# Save output data in file

    echo -n "$K" >> "$outfile"
    for l in "${likes[@]}"; do
        echo -n ",$l" >> "$outfile"
    done
    echo "" >> "$outfile"
done
```
# Indexing BAM files
```
for f in /vol/storage/project_BAM/ExtraEur/ExtraEur_downsampled_10/*.bam; do
    samtools index -@ 8 "$f"
done
```
# Coverage calculation for circo plots
```
BAM_DIR="/vol/storage/project_BAM/Intermedius/Intermed_downsampled_10" 
OUTPUT_FILE="/vol/storage/project_BAM/Intermedius/coverage_genome/mean_depth_inter_genomewide_10.txt"


# Create a list of all BAM files
BAM_FILES=$(ls "$BAM_DIR"/*.bam)

# Define your  chromosomes

CHRS=("NC_031768.1" "NC_031769.1" "NC_031770.1" "NC_031771.1" "NC_031772.1" "NC_031773.1" "NC_031774.1" "NC_031775.1" "NC_031776.1" "NC_031777.1" "NC_031778.1" "NC_031779.1" "NC_031780.1" "NC_031781.1" "NC_031782.1" "NC_031783.1" "NC_031784.1" "NC_031785.1" "NC_031786.1" "NC_031787.1" "NC_031788.1" "NC_031789.1" "NC_031790.1" "NC_031791.1" "NC_031792.1" "NC_031793.1" "NC_031794.1" "NC_031795.1" "NC_031796.1" "NC_031797.1")


> "$OUTPUT_FILE"

echo "Processing all BAM files across 7 chromosomes..."

for CHR in "${CHRS[@]}"; do
    echo "Current Chromosome: $CHR"

    
    samtools depth -a -@ 20 -r "$CHR" $BAM_FILES | \
    awk -v chrom="$CHR" '{
        sum_row = 0; 
        for(i=3; i<=NF; i++) sum_row += $i; 
        
        # Mean across all BAM files for this specific position
        avg_row = sum_row / (NF-2);
        total_window += avg_row;
        
        # We use a separate counter for positions within the chromosome
        pos_count++;
    } 
    pos_count % 10000 == 0 {
        # Print the actual Chromosome Name ($1 or the chrom variable)
        print chrom, pos_count-9999, pos_count, total_window/10000; 
        total_window = 0;
    }' >> "$OUTPUT_FILE"
    
    # Reset pos_count for the next chromosome in the loop
    pos_count=0
done

echo "Done! Results saved to $OUTPUT_FILE"
```
# SFS
```
angsd -b /vol/storage/project_BAM/EUExtra_downsampled_ALL/angsd_10_Extra/ExtraEur_down_10.txt -rf /vol/storage/bam_angsd/statistics_fst/CHROMIS_chr1.txt -doSaf 1 -out output_EurExtra_10x_chr1 -anc /vol/storage/genome/GCF_001522545.3_Parus_major1.1_genomic.fna -GL 2 -P 12

realSFS output_EurExtra_10x_chr1.saf.idx -P 20 -fold 1 > out_EurExtra_10x_chr1.sfs
```
# FST: 
```
# after SFS commands add
realSFS fst index  output_EurExtra.saf.idx output_Intermedius.saf.idx -sfs EurExtra_Intermedius.ml -fstout here_EurExtra_Intermedius -P 12

realSFS fst stats here_Eur10_Intermedius.fst.idx

realSFS fst stats2 here_Eur10_Intermedius.fst.idx -win 500000 -step 10000 > output_Eur10_Intermedius.slidingwindow
```
# Thetas
```
# after the other SFS command add
realSFS saf2theta output_EU10_1x.saf.idx -sfs out_EU10_1x_fold.sfs -outname out_EU10_1x_folded -P 12

thetaStat do_stat out_EU10_10x_folded.thetas.idx -win 50000 -step 10000  -outnames theta_EU10_10x_folded.thetasWindow.gz
```

