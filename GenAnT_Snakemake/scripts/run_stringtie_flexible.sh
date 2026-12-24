#!/bin/bash


outDir=$1
externalDir=$2
snakeDir=$3
threads=$4
rnaseqCov=$5
isoseqCov=$6
stringtieMerge=$7


mkdir -p $outDir/stringtie_out

# No RNA-seq data
if [[ $(ls $outDir/RNAseq_alignment | wc -l) -eq 0 && $(ls $outDir/ISOseq_alignment | wc -l) -eq 0 ]] ; then

	echo "We did not find short read or long read RNA-seq data (aligned bam files)"
	touch $outDir/transcript_selection/stringtie.gffread.gff # dummy variable for later

fi

if [[ $(ls $outDir/RNAseq_alignment | wc -l) -gt 0 && $(ls $outDir/ISOseq_alignment | wc -l) -gt 0 ]] ; then

	echo "We detected short read and long read RNAseq data, will perform stringite short, long, and mixed depending on data availability for each tissue"

	cd $outDir

	Rscript --vanilla $snakeDir/scripts/organize_stringtie_runs.R # find exact matchng bam files in the ISOseq_alignment and RNAseq_alignment directories

	cd $outDir/stringtie_out

	if [[ $(wc -l < mixed.txt) -gt 0 ]] ; then

		while IFS= read -r line; do
			echo "$line"
			i=$line
			b=`basename $i .bam`
			$externalDir/stringtie/stringtie --mix $outDir/RNAseq_alignment/$i $outDir/ISOseq_alignment/$i -l $b -o $outDir/stringtie_out/$i".mix.gtf" -p $threads --conservative -c $isoseqCov

		done < mixed.txt

	fi


	if [[ $(wc -l < isoseq_only.txt) -gt 0 ]] ; then

		while IFS= read -r line; do
   		 	echo "$line"
   		 	i=$line
   			b=`basename $i .bam`

   			$externalDir/stringtie/stringtie $outDir/ISOseq_alignment/$i -l $b -L -o $outDir/stringtie_out/$i".lr.gtf" -p $threads --conservative -c $isoseqCov

		done < isoseq_only.txt

	fi

		if [[ $(wc -l < rnaseq_only.txt) -gt 0 ]] ; then  

		while IFS= read -r line; do # run stringtie for the tissues with short read RNA-seq

			echo "$line"
			i=$line

			b=`basename $i .bam`

			$externalDir/stringtie/stringtie $outDir/RNAseq_alignment/$i -l $b -o $outDir/stringtie_out/$i".sr.gtf" -p $threads --conservative -c $rnaseqCov

		done < rnaseq_only.txt

	fi

	cd $outDir

	if [  "$stringtieMerge" = "TRUE"  ]; then
  		echo "Merging RNA-seq derived transcripts with stringtie --merge (conservative)."

  			$externalDir/stringtie/stringtie --merge -F 0.1 -T 0.1 -o $outDir/stringtie_out/stringtie.merged.gtf $outDir/stringtie_out/*gtf # merge results

  	else
  		
  		echo "Merging RNA-seq derived transcripts with AGAT (more lenient, reccomended for multiple ISO-seq tissues)"

  		AGAT_SIF=$externalDir/singularity_images/agat.sif

		SINGULARITY_CACHEDIR=$outDir/agat/cachedir
		SINGULARITY_TMPDIR=$outDir/agat/tmpdir

		wd=$outDir/stringtie_out
		mkdir -p $wd/stringtie_gff ; mv $wd/*gtf $wd/stringtie_gff

		cd $wd

		singularity exec --bind ${wd},${PWD},${outDir} ${AGAT_SIF} agat_sp_merge_annotations.pl --gff $wd/stringtie_gff --out $outDir/stringtie_out/stringtie.merged.gtf

		cd $outDir

	fi

	gffread $outDir/stringtie_out/stringtie.merged.gtf --keep-genes -o $outDir/transcript_selection/stringtie.gffread.gff # make compatible with downstreat steps




fi

if [[ $(ls $outDir/RNAseq_alignment | wc -l) -gt 0 && $(ls $outDir/ISOseq_alignment | wc -l) -eq 0  ]] ; then

	echo "Only detected short read RNAseq data." 

	cd $outDir/RNAseq_alignment
	b=`basename $i .bam`

	for i in *.bam ; do $externalDir/stringtie/stringtie $i -l $b -o $outDir/stringtie_out/$i".gtf" -p $threads --conservative -c $rnaseqCov ; done

	if [  "$stringtieMerge" = "TRUE"  ]; then
  		echo "Merging RNA-seq derived transcripts with stringtie --merge (conservative)."

  			$externalDir/stringtie/stringtie --merge -F 0.1 -T 0.1 -o $outDir/stringtie_out/stringtie.merged.gtf $outDir/stringtie_out/*gtf # merge results

  	else
  		
  		echo "Merging RNA-seq derived transcripts with AGAT (more lenient, reccomended for multiple ISO-seq tissues)"

  		AGAT_SIF=$externalDir/singularity_images/agat.sif

		SINGULARITY_CACHEDIR=$outDir/agat/cachedir
		SINGULARITY_TMPDIR=$outDir/agat/tmpdir

		wd=$outDir/stringtie_out
		mkdir -p $wd/stringtie_gff ; mv $wd/*gtf $wd/stringtie_gff

		cd $wd

		singularity exec --bind ${wd},${PWD},${outDir} ${AGAT_SIF} agat_sp_merge_annotations.pl --gff $wd/stringtie_gff --out $outDir/stringtie_out/stringtie.merged.gtf

		cd $outDir

	fi	

	gffread $outDir/stringtie_out/stringtie.merged.gtf --keep-genes -o $outDir/transcript_selection/stringtie.gffread.gff



fi

if [[ $(ls $outDir/RNAseq_alignment | wc -l) -eq 0 && $(ls $outDir/ISOseq_alignment | wc -l) -gt 0  ]] ; then

	echo "Only detected long read RNAseq data (ISOseq)."
	cd $outDir/ISOseq_alignment
	b=`basename $i .bam`

	for i in *.bam ; do $externalDir/stringtie/stringtie $i -l $b -L -o $outDir/stringtie_out/$i".gtf" -p $threads --conservative -c $isoseqCov ; done

		if [  "$stringtieMerge" = "TRUE"  ]; then
  		echo "Merging RNA-seq derived transcripts with stringtie --merge (conservative)."

  			$externalDir/stringtie/stringtie --merge -F 0.1 -T 0.1 -o $outDir/stringtie_out/stringtie.merged.gtf $outDir/stringtie_out/*gtf # merge results

  	else
  		
  		echo "Merging RNA-seq derived transcripts with AGAT (more lenient, reccomended for multiple ISO-seq tissues)"

  		AGAT_SIF=$externalDir/singularity_images/agat.sif

		SINGULARITY_CACHEDIR=$outDir/agat/cachedir
		SINGULARITY_TMPDIR=$outDir/agat/tmpdir

		wd=$outDir/stringtie_out
		mkdir -p $wd/stringtie_gff ; mv $wd/*gtf $wd/stringtie_gff

		cd $wd

		singularity exec --bind ${wd},${PWD},${outDir} ${AGAT_SIF} agat_sp_merge_annotations.pl --gff $wd/stringtie_gff --out $outDir/stringtie_out/stringtie.merged.gtf

		cd $outDir

	fi

	gffread $outDir/stringtie_out/stringtie.merged.gtf --keep-genes -o $outDir/transcript_selection/stringtie.gffread.gff

fi
