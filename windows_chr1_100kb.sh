# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=8:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

#grep -v '#' /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf > /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf_nohead
for i in $(seq 200000000 100000 250000000)
       	do
        j=$(($i -100000))
        echo $j
       	awk -v i="$i" -v j="$j" '$2>=j && $2<=i {print $0}' /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf_nohead | cat header - > windows_vcfs/chr1_snps.processed_${i}.vcf
        done



