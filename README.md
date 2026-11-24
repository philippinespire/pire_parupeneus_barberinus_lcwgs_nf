# pire_parupeneus_barberinus_lcwgs_nf
Nextflow pipelines run on Pbb PGal. Start from Jem Baldisimo's work on [pire_parupeneus_barberinus_lcwgs](https://github.com/philippinespire/pire_parupeneus_barberinus_lcwgs). Goal is to see if the new pipelines address the neutral Fst > all snp FST.

## 1. nf-trim-generode
Malin, November 2026

### 1.1 Get new reference genome
Get a newly available reference genome from Iridian:
```
mkdir /archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/data
cd ../data
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/052/074/985/GCA_052074985.1_ASM5207498v1/GCA_052074985.1_ASM5207498v1_genomic.fna.gz
gunzip GCA_052074985.1_ASM5207498v1_genomic.fna.gz
```

Trim it to >20kb, make dictionary, and index it:
```
salloc
module load container_env seqtk
crun.seqtk seqtk seq -L 20000 GCA_052074985.1_ASM5207498v1_genomic.fna > GCA_052074985.1_ASM5207498v1_genomic_20kb.fna
module unload container_env seqtk
module load container_env samtools/1.19
crun.samtools samtools dict GCA_052074985.1_ASM5207498v1_genomic_20kb.fna -o GCA_052074985.1_ASM5207498v1_genomic_20kb.dict
crun.samtools samtools faidx GCA_052074985.1_ASM5207498v1_genomic_20kb.fna
module unload container_env samtools/1.19
module load container_env bwa
crun bwa index GCA_052074985.1_ASM5207498v1_genomic_20kb.fna # this part is slow
exit
```

How big is it?
```
bash
awk '!/^>/ {sum += length($0)} END {print sum}' GCA_052074985.1_ASM5207498v1_genomic_20kb.fna
```
637,131,346 bp = 637 Mb

How many contigs?
```
grep -c "^>" GCA_052074985.1_ASM5207498v1_genomic_20kb.fna
```
60 contigs


### 1.2 Set up and run
Copy over the base Nextflow files from a local copy (alternatively, could have cloned them from GitHub):
```
rsync -a --exclude='work/' --exclude='inputfiles/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/nf-trim-generode/ nf-trim-generode/
cp /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/.gitignore ./
cd nf-trim-generode
```

Create symlinks to the fastq files from Jem's analysis (e.g., Pbb-AGal_001-Ex1-12E-lcwgs-1-2.1.fq.gz) and rename them appropriately (e.g., `<sampleID>_<extraction>_<index>-<lane>_R1.fq.gz`):
```
mkdir /archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-trim-generode/data/
mkdir /archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-trim-generode/data/symlinks
bash

for f in /archive/carpenterlab/pire/pire_parupeneus_barberinus_lcwgs/2nd_sequencing_run/fq_raw/Pbb-*.fq.gz; do
    [ -e "$f" ] || continue

    if [[ "$f" =~ Pbb-([^-]+)_([0-9]+)-([^-]+)-([^-]+)-lcwgs-([0-9-]+)\.([12])\.fq\.gz$ ]]; then
        lot="${BASH_REMATCH[1]}"        # AGal, CGal, or CVer
        sample_num="${BASH_REMATCH[2]}" # e.g., 009
        extraction="${BASH_REMATCH[3]}" # e.g., Ex1
        index_tag="${BASH_REMATCH[4]}"  # e.g., 1E
        run_tag="${BASH_REMATCH[5]}"    # e.g., 1-1, 4-1, 1-2, or 4-2
        read_pair="${BASH_REMATCH[6]}"  # 1 or 2

        new_name="Pbb${lot}${sample_num}_${extraction}_${index_tag}-${run_tag}_R${read_pair}.fq.gz"
        target_path="$(readlink -f "$f")"

        ln -sf "${target_path}" "data/symlinks/${new_name}"
    fi
done
```

Create `samplesheet.csv` from the symlinks using the 4th filename character (e.g, PbbAGal) to determine era:
```
bash
mkdir inputfiles
(echo "sample,era"; ls ./data/symlinks/*fq.gz | xargs -n1 basename | cut -d "_" -f1,2,3 | uniq | awk '{
    type = substr($0, 4, 1)
    if (type == "A") 
        print $0 ",historical"
    else if (type == "C") 
        print $0 ",modern"
    else 
        print $0 ",modern"
}') > ./inputfiles/samplesheet.csv
```

Update `main.nf` to use the new reference and point to the symlinks folder.

Run the pipeline:
```
tmux new -s pbbtrimgen
bash # loads my local miniconda environment
cd /archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/nf-trim-generode
module load container_env nextflow
nextflow run main.nf -profile wahab -resume
```

### 1.3 Summary plots
Shows expected historical damage patterns. Lots of softclipping, as in other species.
![Amber mismatch](nf-trim-generode/results/summary_reports/amber_mismatch_frequencies.png)
![Mapdamage mismatch](nf-trim-generode/results/summary_reports/mapdamage_overlay.png)
![Amber read lengths](nf-trim-generode/results/summary_reports/amber_read_length_distribution.png)

Contig JBPRLB010000010.1 has unusually high coverage in both historical and modern samples.
![depth by contig](nf-trim-generode/results/summary_reports/depth_by_contig_histogram.png)
![depth by individual](nf-trim-generode/results/summary_reports/depth_by_individual_histogram.png)
![individual summaries](nf-trim-generode/results/summary_reports/individual_summary_metrics_boxplots.png)
![genome masking tracks](nf-trim-generode/results/summary_reports/genome_masking_manhattan.png)

Add up how much was masked by repeatmodeler and CpG extraction:
```
bash
awk '
FNR==NR { total_bp += $2; next }
{ masked_bp += ($3 - $2) }
END {
    printf "Total genome bp:  %d\n", total_bp
    printf "Total masked bp:  %d\n", masked_bp
    printf "Percent masked:   %.2f%%\n", (masked_bp / total_bp) * 100
}' data/GCA_052074985.1_ASM5207498v1_genomic_20kb.fna.fai nf-trim-generode/results/large_data/reference/GCA_052074985.1_ASM5207498v1_genomic_20kb.combined_mask.bed
```
Reports:
```
Total genome bp:  637131346
Total masked bp:  159896624
Percent masked:   25.10%
```

### 1.4 Clean up
Remove the 622G temporary work directory:
```
du -h nf-trim-generode/ --max-depth=1
rm -r nf-pipelines/nf-trim-generode/work/
```
## 2 nf-angsd-selection
Malin, 2026 November.

Start by copying over the pipeline from the repo:
```
rsync -a --exclude='work/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/nf-pipelines/nf-angsd-selection/ nf-angsd-selection/
cd nf-angsd-selection
``````

Make a contig list for the Iridian genome, keeping only the first column when contig names have spaces in them:
```
awk '/^>/ {sub(/^>/, ""); print $1}' /archive/carpenterlab/pire/mpinsky/pire_parupeneus_barberinus_lcwgs_nf/data/GCA_052074985.1_ASM5207498v1_genomic_20kb.fna > inputfiles/contig_list.txt
```
Manually remove JBPRLB010000010.1 that had unusually high depth in `nf-trim-generode`.

Make the samplesheet with a custom script:
```
bash scripts/make_samplesheet_from_bam.sh
```

Manually removed individuals that Jem Balisimo identified as outliers: PbbAGal005, PbbAGal012, PbbAGal019, PbbAGal030 based on `/archive/carpenterlab/pire/pire_parupeneus_barberinus_lcwgs/nf-angsd-diversity-nooutlier/inputfiles/samplesheet.csv`.

Many historical individuals have low depth. Drop `min_ind_frac` to 0.5. Set to use the new reference and the repeat-masking from `nf-trim-generode`. Set generations to 21.3 based on a generation time of 5.3 (see `/archive/carpenterlab/pire/pire_parupeneus_barberinus_lcwgs/nf-angsd-diversity-nooutlier/scripts/Ne_estimation_Pbb.R`).

Start nextflow:
```
tmux new -s pbbangsel
bash
module load container_env nextflow/23.10.1
cd /archive/carpenterlab/pire/mpinsky/pire_chromis_viridis_lcwgs/nf-pipelines/nf-angsd-selection
nextflow run main.nf -profile wahab -resume
```