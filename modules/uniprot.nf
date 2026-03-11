#!/usr/bin/env nextflow

nextflow.enable.dsl=2


/*
.META:
1. UniProtKB-AC 
2. ID_type 
3. ID
*/
process dl_human_ids {

    publishDir "${out_dir}",
                pattern: 'databases/uniprot/HUMAN_9606_idmapping.dat.gz',
                mode: 'copy'

    output:
        path 'databases/uniprot/HUMAN_9606_idmapping.dat.gz'

    shell:
    """
    mkdir -p databases/uniprot

    wget -P databases/uniprot '${params.url_human_proteome}'
    """

}


/*
3-fields tab-delimited file

provides mapping in this order:

IDa --->  UniProt AC ---> IDb

all ids of nomenclature IDa are mapped to the corresponding UniProt ACs,
and the UniProt ACs are then mapped to the corresponding ids of nomenclature
IDb. For example, all ENSP ids are mapped to their UniProt AC. Then, each of
the UniProt AC identifiers is mapped to HGNC ids.

.META:
1. IDa
2. UniProt AC referred to IDa
3. IDb referred to UniProt AC
*/
process IDa2uniprot2IDb {

    publishDir "${out_dir}",
                pattern: "databases/uniprot/${IDa}2uniprot2${IDb}.tsv",
                mode: 'copy'

    input:
        path 'input/mapping.tsv.gz'
        val IDa
        val IDb

    output:
        path "databases/uniprot/${IDa}2uniprot2${IDb}.tsv"

    script:
    """
    mkdir -p databases/uniprot

    zcat input/mapping.tsv.gz \\
        | grep -w -f <(echo -e "${IDa}\\n${IDb}") \\
        | sed -r 's/\\.[0-9]+\$//' \\
        | gzip > mapping.tsv.gz

    IDa2uniprot2IDb.py \\
        mapping.tsv.gz \\
        ${IDa} \\
        ${IDb} \\
        > databases/uniprot/${IDa}2uniprot2${IDb}.tsv
    """

}