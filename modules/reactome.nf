#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
download Reactome reactions IDs and metadata
*/
process dl_reactome {

    publishDir "${out_dir}", pattern: "databases/reactome/*", mode: 'copy'

    output:
        path 'databases/reactome/ReactomePathways.txt',
            emit: pathway_ids
        path 'databases/reactome/ReactomePathwaysRelation.txt',
            emit: hierarchy
        path 'databases/reactome/Ensembl2Reactome.txt',
            emit: uniprot_ids

    script:
    """
    mkdir -p databases/reactome/
    wget -O databases/reactome/ReactomePathways.txt ${params.url_ReactomePathways}
    wget -O databases/reactome/ReactomePathwaysRelation.txt ${params.url_ReactomePathwaysRelation}
    wget -O databases/reactome/Ensembl2Reactome.txt ${params.url_Ensembl2Reactome}
    """
}


/*
get reactome leaf nodes for homo sapiens
*/
process get_reactome_human_leaf_nodes {

    publishDir "${out_dir}", pattern: "databases/reactome/*", mode: 'copy'

    input:
        path 'input/ReactomePathwaysRelation.txt'
        path 'input/ReactomePathways.txt'

    output:
        path 'databases/reactome/human_leaf_nodes.txt'

    script:
    """
    mkdir -p databases/reactome/

    get_reactome_leaf_nodes.py \\
        input/ReactomePathwaysRelation.txt \\
        > leaf_nodes.txt

    awk -F "\\t" '\$3=="Homo sapiens"{print \$1}' input/ReactomePathways.txt \\
        > human_reactome_ids.txt

    grep -f human_reactome_ids.txt < leaf_nodes.txt \\
        > databases/reactome/human_leaf_nodes.txt
    """
}


/*
get ENSEMBL --> Reactome associations for homo sapiens on leaf nodes
*/
process get_ensembl_reactome_associations {

    publishDir "${out_dir}", pattern: "databases/reactome/*", mode: 'copy'

    input:
        path 'input/Ensembl2Reactome.tsv'
        path 'input/human_leaf_nodes.txt'

    output:
        path 'databases/reactome/human_leaf_nodes_ensembl_reactome_associations.tsv'

    script:
    """
    mkdir -p databases/reactome/

    awk -F "\\t" '\$6=="Homo sapiens"{print \$1"\\t"\$2"\\t"\$4}' input/Ensembl2Reactome.tsv \\
        | grep -f input/human_leaf_nodes.txt \\
        > databases/reactome/human_leaf_nodes_ensembl_reactome_associations.tsv
    """
}