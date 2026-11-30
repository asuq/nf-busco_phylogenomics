#!/usr/bin/env nextflow
nextflow.enable.dsl=2


//-- Help Message ---------------------------------------------------------------

def helpMessage() {
  log.info """
  ===============================
  BUSCO Phylogenomics Pipeline
  Nextflow pipeline for BUSCO-based multigene phylogenomics
  Version: ${params.version}
  Author : Akito Shima (ASUQ)
  Email: akito.shima@oist.jp
  ===============================
  Usage: nextflow run main.nf [parameters]

  Required parameters:
    --sample      Path to sample.csv (header: sample,fasta)
    --lineage     BUSCO lineage name or path to an unpacked lineage directory

  Optional parameters:
    --help        Show this help message
    --outdir      Output directory (default: ./output)
    --fraction    Comma-separated completeness fractions (default: 0.8,0.9,1.0; exact values such as 0.999 are supported)
    --busco_tar   Compress BUSCO high-file-count folders with --tar (default: true)
    --busco_opts  Extra BUSCO flags (default: "")
    --mafft_opts  MAFFT options (default: --globalpair --maxiterate 1000)
    --trimal_opts trimAl options (default: -automated1)
    --amas_opts   AMAS concat options (default: --in-format fasta --data-type aa --part-format nexus --cores \$task.cpus)
    --iqtree_opts IQ-TREE options (default: -B 1000 -alrt 1000 -m MFP+MERGE -T \$task.cpus)
  """.stripIndent()
}


def missingParametersError() {
    log.error "Missing input parameters"
    helpMessage()
    error "Please provide all required parameters: --sample and --lineage"
}


def parseFractions(String fractionArg) {
    def fractions = []
    fractionArg.split(',').each { token ->
        def trimmed = token.trim()
        if (!trimmed) {
            error "fractions must be comma-separated numbers"
        }

        def fraction = null
        try {
            fraction = new BigDecimal(trimmed)
        }
        catch (NumberFormatException _e) {
            error "fractions must be comma-separated numbers"
        }

        if (fraction <= 0 || fraction > 1) {
            error "fractions must be numbers between 0 and 1"
        }

        fractions << fraction.stripTrailingZeros()
    }

    if (!fractions) {
        error "fractions must be comma-separated numbers"
    }

    return fractions.toSet().toList().sort()
}


def fractionLabel(BigDecimal fraction) {
    def pct = fraction.multiply(new BigDecimal('100')).stripTrailingZeros().toPlainString()
    return "frac${pct.replace('.', '_')}pct"
}


//-- Processes -----------------------------------------------------------------

// Download BUSCO dataset for offline use
process download_busco_dataset {
    label 'process_single'

    publishDir "${params.outdir}/busco_downloads", mode: 'copy'

    input:
    val lineage

    output:
    path "busco_downloads", emit: downloads

    script:
    """
    busco --download "${lineage}"
    """

    stub:
    """
    echo "Stub process for downloading BUSCO dataset: ${lineage}"
    mkdir -p "busco_downloads/lineages/${lineage}"
    """
}

// Run BUSCO for each sample in offline mode
process busco {
    label 'process_high_memory'
    tag   "${sample}"

    publishDir "${params.outdir}/busco", mode: 'copy'

    input:
    tuple val(sample), path(fasta)
    path lineage_dir
    val busco_opts

    output:
    path "${sample}", emit: busco_dir

    script:
    def busco_user_opts = busco_opts ?: ''
    def busco_tar_enabled = params.busco_tar.toString().toBoolean()
    def busco_has_tar = busco_user_opts.tokenize().contains('--tar')
    def busco_tar = busco_tar_enabled && !busco_has_tar ? '--tar' : ''
    def busco_extra_opts = [busco_tar, busco_user_opts].findAll { it }.join(' ')
    """
    busco --in "${fasta}" \
          --lineage_dataset "./${lineage_dir}" \
          --out "${sample}/busco_output" \
          --mode genome \
          --cpu ${task.cpus} \
          --offline \
          ${busco_extra_opts}
    """

    stub:
    """
    echo "Stub process for BUSCO: ${sample}"
    mkdir -p "${sample}/busco_output"
    """
}

// Collect per-gene FASTA files from BUSCO outputs
process collect_and_select_genes {
    label 'process_low'

    publishDir "${params.outdir}", mode: 'copy'

    input:
    path sample_busco, stageAs: 'busco/*'
    val fractions

    output:
    path 'seqs', emit: seqs_dir
    path "frac*pct_results", emit: frac_results

    script:
    """
    "${projectDir}/bin/busco_multigene_tree.py" collect \
      --input_dir 'busco' --out_dir '.' --cores ${task.cpus}

    "${projectDir}/bin/busco_multigene_tree.py" select \
      --input_dir 'busco' --out_dir '.' \
      --fraction ${fractions} --cores ${task.cpus}
    """

    stub:
    """
    echo "Stub process for collecting and selecting BUSCO genes"
    mkdir -p seqs/raw frac100pct_results
    touch seqs/raw/geneA.faa
    printf 'Number of genes considered: 1\\nAnalyzed genes:\\ngeneA\\n' > frac100pct_results/frac100pct_genes.txt
    """
}

// Align and trim genes
process align_genes {
    label 'process_high'
    tag   "${gene}"

    publishDir "${params.outdir}/seqs/aligned", pattern: '*_aligned.faa', mode: 'copy'
    publishDir "${params.outdir}/seqs/trimmed", pattern: '*_{trimmed.faa,columns.txt}', mode: 'copy'

    input:
    tuple val(gene), path(faa)

    output:
    path "${gene}_aligned.faa", emit: aligned
    path "${gene}_trimmed.faa", emit: trimmed
    path "${gene}_columns.txt", emit: columns

    script:
    def mafft_opts  = (params.mafft_opts  ?: '')
    def trimal_opts = (params.trimal_opts ?: '')
    """
    mafft ${mafft_opts} --thread ${task.cpus} --threadtb ${task.cpus} \
      --threadit ${task.cpus} "${faa}" > "${gene}_aligned.faa"

    trimal ${trimal_opts} \
      -in  "${gene}_aligned.faa" \
      -out "${gene}_trimmed.faa" \
      -colnumbering > "${gene}_columns.txt"
    """

    stub:
    """
    echo "Stub process for aligning and trimming gene: ${gene}"
    touch "${gene}_aligned.faa"
    touch "${gene}_trimmed.faa" "${gene}_columns.txt"
    """
}

// Concatenate trimmed gene alignments
process concat_alignments {
    label 'process_medium'
    tag   "${frac_label}"

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
        "${frac_label}_results/${filename}"
    }

    input:
    tuple val(frac_label), path(gene_list)
    path  trimmed_all                 // all *_trimmed.faa staged as inputs

    output:
    tuple val(frac_label), path("concat.faa"), path("partitions.nex"), optional: true, emit: concat_files

    script:
    def amas_opts   = (params.amas_opts   ?: '')
    """
    readarray -t GENES < <(tail -n +3 "${gene_list}" | sed -e 's/\r\$//' -e '/^[[:space:]]*\$/d')

    if [ "\${#GENES[@]}" -eq 0 ]; then
      echo "[WARNING] No genes found in the fraction file: ${gene_list}" >&2
      exit 0
    fi

    TRIMMED_FILES=""
    for gene in "\${GENES[@]}"; do
      f="\${gene}_trimmed.faa"
      [[ -f "\$f" ]] || { echo "[ERROR] Missing trimmed file: \$f" >&2; exit 2; }
      TRIMMED_FILES+="\$f "
    done

    AMAS.py concat ${amas_opts} \
      --cores ${task.cpus} \
      --concat-out  concat.faa \
      --concat-part partitions.nex \
      --in-files \${TRIMMED_FILES}
    """

    stub:
    """
    echo "Stub process for concatenating alignments for fraction ${frac_label}"
    touch "concat.faa"
    touch "partitions.nex"
    """
}

// Infer phylogenetic trees from concatenated alignments
process run_iqtree {
    label 'process_medium'
    tag   "${frac_label}"

    publishDir "${params.outdir}", mode: 'copy', saveAs: { filename ->
        "${frac_label}_results/${filename}"
    }

    input:
    tuple val(frac_label), path(concat_faa), path(partition_file)

    output:
    path "${frac_label}*", optional: true

    script:
    def iqtree_opts = (params.iqtree_opts ?: '')
    """

    iqtree ${iqtree_opts} \
      -T   ${task.cpus} \
      -s   "${concat_faa}" \
      -p   "${partition_file}" \
      -pre "${frac_label}"
    """

    stub:
    """
    echo "Stub process for inferring trees for fraction ${frac_label}"
    touch "${frac_label}.best_model.nex"
    touch "${frac_label}.best_scheme"
    touch "${frac_label}.best_scheme.nex"
    touch "${frac_label}.bionj"
    touch "${frac_label}.ckp.gz"
    touch "${frac_label}.contree"
    touch "${frac_label}.iqtree"
    touch "${frac_label}.log"
    touch "${frac_label}.mldist"
    touch "${frac_label}.model.gz"
    touch "${frac_label}.splits.nex"
    touch "${frac_label}.treefile"
    """
}


//-- Workflow ------------------------------------------------------------------
workflow {
  // Parameter parsing
  if (params.help) {
    helpMessage()
    exit 0
  }

  if (params.sample == null || params.lineage == null) {
    missingParametersError()
    exit 1
  }

  // Read fractions (e.g. "0.8,0.99,0.999"), pick smallest for alignment
  frac_list = parseFractions(params.fraction as String)
  smallest_label = fractionLabel(frac_list[0])

  // Channel setup
  fasta_ch = channel.fromPath(params.sample, checkIfExists: true)
                    .splitCsv(strip: true, header: true)
                    .map { row -> tuple(row.sample, file(row.fasta)) }

  // Explicit paths freeze the local dataset. Names still use BUSCO's downloader.
  lineage_arg = params.lineage as String
  if (lineage_arg.contains('/')) {
    staged_lineage = file(lineage_arg, checkIfExists: true)
    if (!staged_lineage.resolve('dataset.cfg').isFile()) {
      error "BUSCO lineage directory lacks dataset.cfg: ${lineage_arg}"
    }
    busco_db = channel.value(staged_lineage)
  }
  else {
    busco_db = download_busco_dataset(lineage_arg).downloads
      .map { dir -> dir.resolve("lineages/${lineage_arg}") }
  }

  // Run BUSCO for each sample
  busco_results = busco(fasta_ch, busco_db, params.busco_opts)
                      .collect()

  // Collect and select genes from BUSCO results
  busco_genes = collect_and_select_genes(busco_results, params.fraction)

  // Build gene channel for the smallest fraction only -> per-gene alignment input
  min_frac_gene_ch = busco_genes.frac_results
                                .flatten()
                                .filter { dir -> dir.name == "${smallest_label}_results" }
                                .map { dir -> file("${dir}/${smallest_label}_genes.txt") }
                                .splitText()
                                .map { line -> line.trim() }         // remove newline (\n)
                                .filter { line ->
                                  line &&                            // drop blanks
                                  !line.startsWith('Number of genes considered') &&
                                  !line.startsWith('Analyzed genes') // drop the 2 header lines
                                }


  // raw dir path from 'seqs' output
  raw_dir_ch = busco_genes.seqs_dir
                          .map { dir -> file("${dir}/raw") }

  // Create (gene, fasta) tuples by combining gene list + raw dir
  gene_ch = min_frac_gene_ch.combine(raw_dir_ch)
                            .map { gene, rawDir -> tuple(gene, file("${rawDir}/${gene}.faa")) }

  // Align & trim each gene
  aligned = align_genes(gene_ch)

  // Gather all trimmed files to feed each concatenation task
  trimmed_all_ch = aligned.trimmed.collect()

  // Build (fraction_label, gene_list_file) tuples for all fractions found
  frac_gene_file_ch = busco_genes.frac_results
                                .flatten()
                                .map { dir ->
                                    def suffix = '_results'
                                    assert dir.name.endsWith(suffix) : "Unexpected directory name: ${dir.name}"
                                    def frac_label = dir.name.substring(0, dir.name.length() - suffix.length())
                                    assert frac_label.startsWith('frac') && frac_label.endsWith('pct') : "Unexpected fraction label: ${frac_label}"
                                    tuple(frac_label, file("${dir}/${frac_label}_genes.txt"))
                                }

  // Run one AMAS concat job and one IQ-TREE job per fraction label in parallel
  concat_results = concat_alignments(frac_gene_file_ch, trimmed_all_ch)
  run_iqtree(concat_results.concat_files)
}
