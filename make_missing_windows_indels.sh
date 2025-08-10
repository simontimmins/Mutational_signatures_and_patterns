# Grid Engine options go here, e.g.:
#$ -cwd
#$ -l h_rt=8:00:00
#$ -l h_vmem=24G
#$ -l rl9=true
#$ -m ae

source /etc/profile.d/modules.sh
indels=/exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/gnomad_v4_chr1_indels.vcf
#bcftools filter -i  "INFO/AC = 1 && INFO/AN > 100000" ${indels} > ${indels}.singletons
grep -v '#' ${indels}.singletons > ${indels}.singletons_nohead
#grep '#' /exports/igmm/eddie/semple-lab/stimmins/gnomad_v4/gnomad_v4_chr1_indels.vcf > header_indels
dir=/exports/igmm/eddie/semple-lab/stimmins/mutational_patterns/windows_vcfs_indels_stons
mkdir -p $dir
filename=${dir}/chr1_indels.processed_${i}.vcf

for i in $(seq 0 100000 25000000)
        do
        j=$(($i -100000))
        echo $j
	filename=${dir}/chr1_indels.processed_${i}.vcf
	echo $filename
        if [ ! -f $filename ]
            then
            awk -v i="$i" -v j="$j" '$2>=j && $2<=i {print $0}'  ${indels}.singletons_nohead | cat header_indels - > $filename
            echo 'making file that was missing:', ${filename}
        fi
        done
    


