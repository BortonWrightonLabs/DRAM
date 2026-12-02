/*
 * Return the total number of bytes represented by a path, directory, or nested
 * collection of paths. Directory contents are summed recursively.
 */
def resourceBytes(value) {
    if (value == null) {
        return 0L
    }
    if (value instanceof Map) {
        return value.values().collect { resourceBytes(it) }.sum(0L) as long
    }
    if (value instanceof Collection) {
        return value.collect { resourceBytes(it) }.sum(0L) as long
    }
    if (value.getClass().isArray()) {
        return value.collect { resourceBytes(it) }.sum(0L) as long
    }
    if (value.isFile()) {
        return value.size() as long
    }
    if (value.isDirectory()) {
        def bytes = 0L
        value.eachFileRecurse { entry ->
            if (entry.isFile()) {
                bytes += entry.size() as long
            }
        }
        return bytes
    }

    throw new IllegalArgumentException(
        "Cannot calculate resource size for ${value.getClass().name}"
    )
}

def resourceClass(bytes) {
    def thresholds = [params.resource_class_small_max_size, params.resource_class_medium_max_size].collect { value ->
        def normalized = value.toString().replaceFirst(/\.(?=\s*[KMGT]?B$)/, '')
        nextflow.util.MemoryUnit.of(normalized).toBytes()
    }
    def (small_max_bytes, medium_max_bytes) = thresholds

    if (small_max_bytes < 1 || medium_max_bytes <= small_max_bytes) {
        throw new IllegalArgumentException(
            'Resource class thresholds must be positive, with resource_class_small_max_size < resource_class_medium_max_size'
        )
    }

    if (bytes <= small_max_bytes) {
        return 'small'
    }
    if (bytes <= medium_max_bytes) {
        return 'medium'
    }
    return 'large'
}

/*
 * Memory one search needs from an MMseqs2 index, given its `<db>.idx.index`.
 * A split index (createindex --split-memory-limit or --split) holds several
 * chunks of the k-mer table; a search holds the shared entries plus one chunk.
 * An unsplit index comes out as its whole size.
 *
 * The .idx.index layout is MMseqs2's documented database index (ID, offset,
 * length per line), but these are observed in MMseqs2 18, not documented.
 * tests/split_index.nf.test checks them on a real index and fails if they change:
 * - chunk-specific entries repeat as id + 1000 * chunk;
 * - offsets run across the data pieces (<db>.idx, or .idx.0, .idx.1, ...) in order;
 * - the length column keeps only the low 32 bits, so sizes come from the gap to the next offset;
 * - entries can point at the same bytes, which are counted once.
 * Anything unexpected falls back to the whole index, which asks for too much, not too little.
 */
def indexMemory(index) {
    def data = index.name - ~/\.index$/
    def pieces = index.parent.listFiles().findAll { it.isFile() && (it.name == data || it.name ==~ /${java.util.regex.Pattern.quote(data)}\.\d+/) }
    long total = pieces.sum(0L) { it.size() } as long
    try {
        def entries = index.readLines().findAll { it }.collect { line ->
            def fields = line.split('\t')
            [id: fields[0] as long, offset: fields[1] as long]
        }
        def offsets = (entries*.offset as Set).sort() + [total]
        def span = [offsets[0..-2], offsets[1..-1]].transpose().collectEntries { start, end -> [(start): end - start] }
        def chunked = entries.findAll { it.id >= 1000 }.collect { it.id % 1000 } as Set
        long shared = 0L
        def chunks = [:].withDefault { 0L }
        entries.unique { it.offset }.each {
            if (chunked.contains(it.id % 1000)) {
                chunks[it.id.intdiv(1000)] += span[it.offset]
            } else {
                shared += span[it.offset]
            }
        }
        long needed = shared + (chunks.values().max() ?: 0L)
        return needed > 0 && needed <= total ? needed : total
    } catch (Exception e) {
        return total
    }
}

/*
 * Size of a search target, for sizing search tasks by database rather than
 * only by genome. `bytes` is what one search has to hold: for an MMseqs2
 * database with an index, the index (one chunk of it, if split: indexMemory);
 * otherwise the whole database. `indexed` says whether there is an index.
 * `small` marks databases whose searches take seconds, so extra CPUs would only sit reserved.
 */
def searchTarget(database) {
    def indexes = database.isDirectory()
        ? database.listFiles().findAll { it.isFile() && it.name.endsWith('.idx.index') }
        : []
    def bytes = indexes ? indexes.collect { indexMemory(it) }.max() as long : resourceBytes(database)
    // 4 GiB separates the seconds-long searches (MEROPS index 3.1 GiB, the HMM
    // sets under 100 MiB) from KOfam, VOG, Pfam, KEGG and UniRef.
    return [bytes: bytes, indexed: !indexes.isEmpty(), small: bytes < 4L * 1024L * 1024L * 1024L]
}
