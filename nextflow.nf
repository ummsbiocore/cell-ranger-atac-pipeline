$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.reference){params.reference = ""} 

if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_17_1_g_21}
 (g_17_0_g_19) = [g_17_1_g_21]
 } else {  
	g_17_1_g_21 = Channel.empty()
	g_17_0_g_19 = Channel.empty()
 }

Channel.value(params.mate).set{g_18_0_g_21}
(g_18_1_g_19) = [g_18_0_g_21]
g_26_1_g_20 = file(params.reference, type: 'any')
g_26_2_g_19 = file(params.reference, type: 'any')

//* params.run_Cell_Ranger_Count =  "yes"  //* @dropdown @options:"yes","no" @show_settings:"Cell_Ranger_ATAC_Count"
//* params.reference =  ""  //*  @input 


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process Cell_Ranger_ATAC_Count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_outs$/) "cellranger_count/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_web_summary.html$/) "count_web_summary/$filename"}
input:
 tuple val(name), file(reads)
 val mate
 path reference

output:
 path "${name}_outs"  ,emit:g_19_outputDir00_g_20 
 path "${name}_web_summary.html"  ,emit:g_19_outputHTML11 

when:
params.run_Cell_Ranger_Count == "yes"

script:
sample = name
nameAll = reads.toString()
nameArray = nameAll.split(' ')
if (mate == "pair"){
    read1 = nameArray[0]
    read2 = nameArray[1]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
        read1 = read1 + ".gz"
        read2 = read2 + ".gz"
        runGzip = "ls * | xargs -i echo gzip -f {} | sh"
    }
    mvReads = "mv " +read1 +" reads/"+ name + "_S1_L001_R1_001.fastq.gz && mv " +read2 +" reads/"+ name + "_S1_L001_R2_001.fastq.gz"  
} else if (mate == "single") {
    read1 = nameArray[0]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
        read1 = read1 + ".gz"
        runGzip = "ls * | xargs -i echo gzip -f {} | sh"
    }
    mvReads = "mv " +read1 +" reads/"+ name + "_S1_L001_R1_001.fastq.gz"
} else if (mate == "triple"){
    read1 = nameArray[0]
    read2 = nameArray[1]
    read3 = nameArray[2]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
        read1 = read1 + ".gz"
        read2 = read2 + ".gz"
        read3 = read3 + ".gz"
        runGzip = "ls * | xargs -i echo gzip -f {} | sh"
    }
    R3pattern = ""
    if (params.ATAC_version == "v1"){
    	R3pattern = "I2"	
    } else if (params.ATAC_version == "v2"){
    	R3pattern = "R3"
    }
    mvReads = "mv " +read1 +" reads/"+ name + "_S1_L001_R1_001.fastq.gz && mv " +read2 +" reads/"+ name + "_S1_L001_R2_001.fastq.gz" + "&& mv " +read3 +" reads/"+ name + "_S1_L001_"+ R3pattern +"_001.fastq.gz" 
}


script:
runID = params.Cell_Ranger_ATAC_Count.runID
runName = (runID.toString() != "") ? "${runID}" : "${name}"
force_cells = params.Cell_Ranger_ATAC_Count.force_cells
dim_reduce = params.Cell_Ranger_ATAC_Count.dim_reduce
downsample = params.Cell_Ranger_ATAC_Count.downsample
force_cells_text = (force_cells.toString() != "") ? "--force-cells=${force_cells}" : ""
dim_reduce_text = (dim_reduce.toString() != "") ? "--dim-reduce=${dim_reduce}" : ""
downsample_text = (downsample.toString() != "") ? "--downsample=${downsample}" : ""
maxMemory = task.memory
CPU = task.cpus

"""
$runGzip
mkdir reads
$mvReads
maxMemory=\$(echo "$maxMemory" | sed 's/ GB\$//')

cellranger-atac count  --localcores=${CPU} --localmem=\${maxMemory} --id=${runName} \
                        --sample=$name \
                        --reference=${reference} \
                        --fastqs=reads \
                        $force_cells_text \
                        $dim_reduce_text \
                        $downsample_text 

mv ${runName}/outs ${name}_outs
rm -rf ${runName}
cp ${name}_outs/web_summary.html ${name}_web_summary.html
"""

}

//* params.reference =  ""  //*  @input 
//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 100
}
//* platform
//* platform
//* autofill

process Cell_Ranger_ATAC_Aggr {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${aggregate_run_id}\/outs$/) "cellranger_aggr/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${aggregate_run_id}_web_summary.html$/) "aggr_web_summary/$filename"}
input:
 path countFolders
 path reference

output:
 path "${aggregate_run_id}/outs"  ,emit:g_20_outputDir00 
 path "${aggregate_run_id}_web_summary.html"  ,emit:g_20_outputHTML11 

when:
params.run_Aggregate_Libraries == "yes"

script:
aggregate_run_id = params.Cell_Ranger_ATAC_Aggr.aggregate_run_id
aggregate_run_id = aggregate_run_id.trim().replaceAll(" ", "_")
normalizeDepth = params.Cell_Ranger_ATAC_Aggr.normalizeDepth
nosecondary = params.Cell_Ranger_ATAC_Aggr.nosecondary
nosecondary_text = (nosecondary.toString() != "no") ? "--nosecondary" : ""
dim_reduce = params.Cell_Ranger_ATAC_Aggr.dim_reduce
maxMemory = task.memory
CPU = task.cpus
"""
maxMemory=\$(echo "$maxMemory" | sed 's/ GB\$//')
for i in \$(echo "$countFolders" | tr ',' ' '); do
    echo "\$i,\$PWD/\$i/fragments.tsv.gz,\$PWD/\$i/singlecell.csv" >> all_libraries.csv
done

echo -e "library_id,fragments,cells\n\$(cat all_libraries.csv)" > all_libraries.csv
cellranger-atac aggr  --localcores=${CPU} --localmem=\${maxMemory} --id=${aggregate_run_id} \
                  --csv=all_libraries.csv \
                  --normalize=${normalizeDepth} \
                  --reference=${reference} \
                  --dim-reduce=${dim_reduce} \
                  $nosecondary_text
cp ${aggregate_run_id}/outs/web_summary.html ${aggregate_run_id}_web_summary.html

"""

}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 10
}
//* platform
//* platform
//* autofill

process FastQC {

input:
 val mate
 tuple val(name), file(reads)

output:
 path '*.{html,zip}'  ,emit:g_21_FastQCout04_g_22 

when:
(params.run_FastQC && (params.run_FastQC == "yes"))

script:
"""
fastqc ${reads} 
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 12
}
//* platform
//* platform
//* autofill

process MultiQC {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /multiqc_report.html$/) "MultiQC/$filename"}
input:
 path "fastqc/*"

output:
 path "multiqc_report.html" ,optional:true  ,emit:g_22_outputHTML00 

container 'quay.io/biocontainers/multiqc:1.21--pyhdfd78af_0'

script:
multiqc_parameters = params.MultiQC.multiqc_parameters
"""
multiqc ${multiqc_parameters}  -d -dd 2 .
"""

}


workflow {


Cell_Ranger_ATAC_Count(g_17_0_g_19,g_18_1_g_19,g_26_2_g_19)
g_19_outputDir00_g_20 = Cell_Ranger_ATAC_Count.out.g_19_outputDir00_g_20
g_19_outputHTML11 = Cell_Ranger_ATAC_Count.out.g_19_outputHTML11


if (!(params.run_Aggregate_Libraries == "yes")){
g_19_outputDir00_g_20.set{g_20_outputDir00}
g_20_outputHTML11 = Channel.empty()
} else {

Cell_Ranger_ATAC_Aggr(g_19_outputDir00_g_20.collect(),g_26_1_g_20)
g_20_outputDir00 = Cell_Ranger_ATAC_Aggr.out.g_20_outputDir00
g_20_outputHTML11 = Cell_Ranger_ATAC_Aggr.out.g_20_outputHTML11
}


FastQC(g_18_0_g_21,g_17_1_g_21)
g_21_FastQCout04_g_22 = FastQC.out.g_21_FastQCout04_g_22


MultiQC(g_21_FastQCout04_g_22.flatten().toList())
g_22_outputHTML00 = MultiQC.out.g_22_outputHTML00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
