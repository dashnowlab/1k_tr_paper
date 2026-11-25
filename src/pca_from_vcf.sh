#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --output=/scratch/alpine/garner1@xsede.org/out/sample-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=garrison.arner@cuanschutz.edu

module load miniforge

DATE=$(date +%Y%m%d)
parq="/scratch/alpine/garner1@xsede.org/ls-expr/output/stacked_1kgp_477S_20261120.parquet"
#parq="/scratch/alpine/garner1@xsede.org/ls-expr/output/stacked_1kgp_477S_${DATE}.parquet"
output_dir="/scratch/alpine/garner1@xsede.org/1k_tr_paper/"

# conda activate 1kp_env
# python python/prep/stack_atarva_data.py --vcf_path /pl/active/dashnowlab/projects/1k_tr_paper/data/1000g-output/merged/1000g-ONT-477S.merged.vcf.gz --samp_path ../data/1kg_ont_500_summary.tsv --out_path $parq

conda activate 1kp_env
#python python/prep/sample_parquet.py --parquet_path $parq --bed /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/catalogs/TR_catalog.99546_loci.homopolymers.20261112_234145.bed.gz --out_path /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_hp-99546.parquet
#python python/prep/sample_parquet.py --parquet_path $parq --bed /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/catalogs/TR_catalog.99546-sampled_loci.20261112_234145.bed.gz --out_path /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_no-hp-99546.parquet
python python/prep/sample_parquet.py --parquet_path $parq --out_path /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_100000.parquet

python -m python.analysis.pca run --input /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_no-hp-99546.parquet --out_dir $output_dir --id_col "sample" --on_col "referenceregion" --values "AT_len_all1" "AT_len_all2" --labels "Pop name" "Sex" "pore" "Sequenced by" "Superpop code" --combine_pop "Superpop code" "Pop name" --extra_lbl "477S_99546_no-homopolymers" --stream
python -m python.analysis.pca run --input /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_hp-99546.parquet --out_dir $output_dir --id_col "sample" --on_col "referenceregion" --values "AT_len_all1" "AT_len_all2" --labels "Pop name" "Sex" "pore" "Sequenced by" "Superpop code" --combine_pop "Superpop code" "Pop name" --extra_lbl "477S_99546_homopolymers" --stream --keep_file
python -m python.analysis.pca run --input /projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_1kgp_477S_${DATE}_100000.parquet --out_dir $output_dir --id_col "sample" --on_col "referenceregion" --values "AT_len_all1" "AT_len_all2" --labels "Pop name" "Sex" "pore" "Sequenced by" "Superpop code" --combine_pop "Superpop code" "Pop name" --extra_lbl "477S_100000" --stream --keep_file
