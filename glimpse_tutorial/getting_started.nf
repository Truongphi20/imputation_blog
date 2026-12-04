nextflow.enable.dsl = 2

/*
========================================================================================
    INPUT PARAMETERS
========================================================================================
*/
params.ref_vcf       = "${projectDir}/../test_data/CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.filtered.shapeit2-duohmm-phased.vcf.gz"
params.bam           = "${projectDir}/../commands/glimpse2/GLIMPSE/tutorial/NA12878_1x_bam/NA12878.bam"
params.map           = "${projectDir}/../commands/glimpse2/GLIMPSE/maps/genetic_maps.b38/chr22.b38.gmap.gz"
params.chr           = "chr22"
params.outdir        = "${projectDir}/../test_data"
params.samples_to_rm = "NA12878,NA12891,NA12892"

/*
========================================================================================
    PROCESSES
========================================================================================
*/

// Step 2.2 & 2.3: Clean Reference Panel and Extract Sites
process PREPARE_REFERENCE {
    tag "$chr"
    publishDir "${params.outdir}/reference_panel", mode: 'copy'

    input:
    path ref_vcf
    path ref_tbi
    val chr
    val samples_to_rm

    output:
    path "1000GP.${chr}.noNA12878.bcf",          emit: bcf
    path "1000GP.${chr}.noNA12878.bcf.csi",      emit: csi
    path "1000GP.${chr}.noNA12878.sites.vcf.gz", emit: sites
    path "1000GP.${chr}.noNA12878.sites.vcf.gz.csi", emit: sites_tbi

    script:
    """
    # Filter sample and multiallelic sites
    bcftools norm -m -any ${ref_vcf} -Ou --threads ${task.cpus} | \\
    bcftools view -m 2 -M 2 -v snps -s ^${samples_to_rm} --threads ${task.cpus} -Ob -o 1000GP.${chr}.noNA12878.bcf
    
    bcftools index -f 1000GP.${chr}.noNA12878.bcf --threads ${task.cpus}

    # Extract sites-only VCF
    bcftools view -G -Oz -o 1000GP.${chr}.noNA12878.sites.vcf.gz 1000GP.${chr}.noNA12878.bcf
    bcftools index -f 1000GP.${chr}.noNA12878.sites.vcf.gz
    """
}

// Step 3: Split Genome into Chunks
process CHUNK {
    tag "$chr"
    publishDir "${params.outdir}/chunks", mode: 'copy'

    input:
    path sites_vcf
    path sites_tbi
    path map_file
    val chr

    output:
    path "chunks.${chr}.txt", emit: chunks_file

    script:
    """
    GLIMPSE2_chunk \\
        --input ${sites_vcf} \\
        --sequential \\
        --region ${chr} \\
        --output chunks.${chr}.txt \\
        --map ${map_file}
    """
}

// Step 4: Split Reference Panel per Chunk
process SPLIT_REFERENCE {
    tag "${chunk_id}"

    publishDir "${params.outdir}/split_reference", mode: 'copy'

    input:
    tuple val(chunk_id), val(irg), val(org), path(ref_bcf), path(ref_csi), path(map_file)

    output:
    tuple val(chunk_id), path("*.bin"), emit: bin_chunk

    script:
    """
    GLIMPSE2_split_reference \\
        --reference ${ref_bcf} \\
        --map ${map_file} \\
        --input-region ${irg} \\
        --output-region ${org} \\
        --output 1000GP
    """
}

// Step 5: Impute and Phase target BAM
process PHASE {
    tag "${chunk_id}"

    publishDir "${params.outdir}/phase", mode: 'copy'

    input:
    tuple val(chunk_id), path(ref_bin), path(bam), path(bai)

    output:
    tuple val(chunk_id), path("imputed_${chunk_id}.bcf"), path("imputed_${chunk_id}.bcf.csi"), emit: imputed_chunk

    script:
    """
    GLIMPSE2_phase \\
        --bam-file ${bam} \\
        --reference ${ref_bin} \\
        --output imputed_${chunk_id}.bcf
    
    bcftools index -f imputed_${chunk_id}.bcf
    """
}

// Step 6: Ligate Chunks Together
process LIGATE {
    tag "$chr"

    publishDir "${params.outdir}/ligate", mode: 'copy'

    input:
    val(chr)
    path(bcf_files)
    path(csi_files)

    output:
    path "NA12878_${chr}_ligated.bcf", emit: final_bcf
    path "list.txt"

    script:
    """
    # Ensure correct chunk ordering using numeric sort
    ls -1v *.bcf > list.txt

    GLIMPSE2_ligate \\
        --input list.txt \\
        --output NA12878_${chr}_ligated.bcf
    """
}

/*
========================================================================================
    WORKFLOW EXECUTION
========================================================================================
*/
workflow {
    ref_vcf_ch = Channel.fromPath(params.ref_vcf)
    ref_tbi_ch = Channel.fromPath("${params.ref_vcf}.tbi")
    bam_ch     = Channel.fromPath(params.bam)
    bai_ch     = Channel.fromPath("${params.bam}.bai")
    map_ch     = Channel.fromPath(params.map)

    // Step 1: Clean Reference and extract sites
    PREPARE_REFERENCE(ref_vcf_ch, ref_tbi_ch, params.chr, params.samples_to_rm)

    // Step 2: Generate chunk definitions
    CHUNK(PREPARE_REFERENCE.out.sites, PREPARE_REFERENCE.out.sites_tbi, map_ch, params.chr)

    // Step 3: Parse chunk file lines into tuples -> (chunk_id, irg, org)
    chunks_ch = CHUNK.out.chunks_file
        .splitCsv(sep: '\t', strip: true)
        .map { row -> 
            def id  = String.format("%02d", row[0] as Integer)
            def irg = row[2]
            def org = row[3]
            return tuple(id, irg, org)
        }

    // Step 4: Split reference in parallel across chunks
    SPLIT_REFERENCE(
        chunks_ch.combine(PREPARE_REFERENCE.out.bcf)
                 .combine(PREPARE_REFERENCE.out.csi)
                 .combine(map_ch)
    )

    // Step 5: Phase/Impute in parallel for each chunk
    PHASE(
        SPLIT_REFERENCE.out.bin_chunk
                        .combine(bam_ch)
                        .combine(bai_ch)
    )

    // Step 6: Collect all imputed chunks and ligate
    LIGATE(
        params.chr,
        PHASE.out.imputed_chunk.map { it[1] }.collect(),
        PHASE.out.imputed_chunk.map { it[2] }.collect()
    )
}