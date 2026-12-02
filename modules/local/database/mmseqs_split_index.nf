process MMSEQS_SPLIT_INDEX {
    label 'process_huge'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_scikit-bio_scipy_mmseqs2:9d5864f776f52aa0' :
        'community.wave.seqera.io/library/python_scikit-bio_scipy_mmseqs2:00f5f2307075f0e0' }"

    tag { db_name }

    input:
    path( mmseqs_database )
    val( db_name )
    val( split_memory )  // MemoryUnit: what one piece of the index may use

    output:
    path( "${db_name}_split" ), emit: split_mmseqs_database

    script:
    def split_mb = (long) (split_memory.toBytes() / (1024 * 1024))
    """
    set -euo pipefail

    source_db="${mmseqs_database}/${db_name}.mmsdb"
    output_dir="${db_name}_split"
    for suffix in '' '.dbtype' '.index' '_h' '_h.dbtype' '_h.index'; do
        if [ ! -s "\${source_db}\${suffix}" ]; then
            echo "ERROR: Input MMseqs database is missing \${source_db}\${suffix}." >&2
            exit 1
        fi
    done

    # The new index sits beside links to the database's own files, never next to the originals.
    mkdir -p "\${output_dir}" mmseqs_tmp
    for file in "${mmseqs_database}"/${db_name}.mmsdb*; do
        case "\${file}" in
            *.idx|*.idx.*) ;;
            *) ln -s "\$(readlink -f "\${file}")" "\${output_dir}/" ;;
        esac
    done

    # set -e stops here if createindex fails; which files it writes is MMseqs2's business.
    mmseqs createindex "\${output_dir}/${db_name}.mmsdb" mmseqs_tmp --split-memory-limit ${split_mb}M --threads ${task.cpus}

    # DRAM's own note, outside MMseqs2's file names: searches need this, not the whole index (mmseqs_search.nf).
    echo ${split_memory.toBytes()} > "\${output_dir}/${db_name}.mmsdb.dram_split_memory"
    """
}
