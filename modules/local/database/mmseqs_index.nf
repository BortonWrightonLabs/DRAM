process MMSEQS_INDEX {
    label 'process_huge'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_scikit-bio_scipy_mmseqs2:9d5864f776f52aa0' :
        'community.wave.seqera.io/library/python_scikit-bio_scipy_mmseqs2:00f5f2307075f0e0' }"

    tag { db_name }

    input:
    path( mmseqs_database, stageAs: "source_database" )  // own name: the output may share the input's (kegg)
    val( db_name )
    val( output_name )
    val( split_memory )  // MemoryUnit: what one chunk of the index may use; null for an unsplit index
    val( copy_files )    // copy the database's own files; otherwise link to them

    output:
    path( output_name ), emit: indexed_database

    script:
    def split_args = split_memory ? "--split-memory-limit ${(long) (split_memory.toBytes() / (1024 * 1024))}M" : ''
    """
    set -euo pipefail

    source_db="${mmseqs_database}/${db_name}.mmsdb"
    for suffix in '' '.dbtype' '.index' '_h' '_h.dbtype' '_h.index'; do
        if [ ! -s "\${source_db}\${suffix}" ]; then
            echo "ERROR: Input MMseqs database is missing \${source_db}\${suffix}." >&2
            exit 1
        fi
    done

    # The database's files, without any index: MMseqs2 allows one index per database.
    # Links save space but tie the output to the original folder; copies stand alone
    # (instant and space-free on filesystems that share blocks, such as btrfs).
    mkdir -p "${output_name}" mmseqs_tmp
    for file in "${mmseqs_database}"/*; do
        case "\${file}" in
            *.idx|*.idx.*) ;;
            *) ${copy_files ? 'cp -rL --reflink=auto "\${file}" "' + output_name + '/"' : 'ln -s "\$(readlink -f "\${file}")" "' + output_name + '/"'} ;;
        esac
    done

    # Searches size themselves from the index's own entry list (indexMemory() in utils_resource_classes.nf).
    mmseqs createindex "${output_name}/${db_name}.mmsdb" mmseqs_tmp ${split_args} --threads ${task.cpus} ${task.ext.args ?: ''}
    """
}
