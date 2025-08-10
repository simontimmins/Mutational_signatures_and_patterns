# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=8:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh

#grep -v '#' /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf > /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf_nohead
dir=/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/windows_vcfs
filename=${dir}/chr1_snps.processed_${i}.vcf

for i in $(seq 0 100000 25000000)
        do
        j=$(($i -100000))
        echo $j
	filename=${dir}/chr1_snps.processed_${i}.vcf
	echo $filename
        if [ ! -f $filename ]
            then
            awk -v i="$i" -v j="$j" '$2>=j && $2<=i {print $0}' /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/chr1_snps.processed.vcf_nohead | cat header - > $filename
            echo 'making file that was missing:', ${filename}
        fi
        done
    


