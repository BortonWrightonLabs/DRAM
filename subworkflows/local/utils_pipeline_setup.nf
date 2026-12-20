include { logColours           } from '../nf-core/utils_nfcore_pipeline'
include { getWorkflowVersion           } from '../nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


def getDBFlag(db_list, db_name, value_for_all, db_path) {
    if (db_list.contains(value_for_all)) {
        if (!file(db_path).exists()) {
            log.warn("Database $db_name not found at path $db_path, skipping")
            return false
        }
        return true
    } else if (db_list.contains(db_name)) {
        return true
    } else {
        return false
    }
}


// A database with an expected version (params.<db_name>_version) must carry it in a
// version.txt in its folder (next to it, when its param names a file), so a run never
// searches a database older or newer than this DRAM expects.
def checkDBVersion(db_name, db_path) {
    def key = "${db_name}_version".toString()
    if (!params.containsKey(key) || !params[key]) {
        return
    }
    def expected = params[key]
    def db = file(db_path)
    def version_file = db.isDirectory() ? db.resolve('version.txt') : db.resolveSibling('version.txt')
    if (!version_file.exists()) {
        error("${db_name}: no version.txt at ${version_file}, so its version can't be checked against the expected ${expected}. Download the database again from Globus, or, to search this copy anyway, write its version into that file.")
    }
    def found = version_file.text.trim()
    // On the command line Nextflow reads --pfam_version 39.0 as the number 39, so numbers compare by value
    def numbers = found.isBigDecimal() && expected.toString().isBigDecimal()
    def same = numbers ? found.toBigDecimal() == expected.toString().toBigDecimal() : found == expected.toString()
    if (!same) {
        error("${db_name}: the database at ${db} is version ${found}, but this DRAM expects ${expected}. Download the current database from Globus (and update DRAM if need be), or pass --${key} ${found} to search it anyway.")
    }
}
