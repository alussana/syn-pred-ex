#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
compute summary statistics for the screen data
*/
process data_summary {

    publishDir "${out_dir}",
        pattern: "data_summary_statistics/*.txt",
        mode: 'copy'

    output:
        path 'data_summary_statistics/compounds.txt', emit: compound_names
        path 'data_summary_statistics/targets_chembl.txt', emit: targets_chembl
        path 'data_summary_statistics/targets_symbol.txt', emit: targets_symbol
        path 'data_summary_statistics/*txt'

    script:
    """
    mkdir -p data_summary_statistics
    
    cut -d "," -f3 ${screen_data_csv} | sed '1d' | sort | uniq -c \\
        > data_summary_statistics/label_counts.txt

    cut -d "," -f1,2 ${screen_data_csv} | sed '1d' | tr ',' '\\n' \\
        | sort | uniq -c > data_summary_statistics/compound_counts.txt

    cut -d "," -f1,2 ${screen_data_csv} | sed '1d' | tr ',' '\\n' \\
        | sort | uniq > data_summary_statistics/compounds.txt

    cut -d "," -f6 ${compound_info_csv} | sed '1d' | tr '|' '\n' | sort -u | awk 'NF' \\
        > data_summary_statistics/targets_chembl.txt

    cut -d "," -f4 ${compound_info_csv} | sed '1d' | tr '|' '\n' | sort -u | awk 'NF' \\
        > data_summary_statistics/targets_symbol.txt
    """

}


/*
find unseen compound combinations
*/
process find_unseen_combinations {

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.tsv",
        mode: 'copy'

    input:
        path "input/compounds.txt"

    output:
        path 'synergy_prediction/unseen_combinations.tsv', emit: unseen_combinations
        path 'synergy_prediction/*tsv'

    script:
    """
    mkdir -p synergy_prediction
    
    cut -d "," -f 1,2 ${screen_data_csv} \\
        | sed '1d' | tr ',' '\\t' | sort | uniq \\
        > combinations.tsv

    make_canonicalized_combinations.py \\
        input/compounds.txt \\
        > synergy_prediction/all_combinations.tsv

    grep -v -x \\
        -f combinations.tsv \\
        synergy_prediction/all_combinations.tsv \\
        > synergy_prediction/unseen_combinations.tsv
    """

}


/*
prepare train dataset features
*/
process make_examples {

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.tsv",
        mode: 'copy'

    input:
        path "input/ensembl_reactome_associations.tsv"
        path "input/unseen_combinations.tsv"

    output:
        path 'synergy_prediction/train_examples.tsv', emit: train_df
        path 'synergy_prediction/test_examples.tsv', emit: test_df

    script:
    """
    mkdir -p synergy_prediction

    make_examples.py \\
        ${screen_data_csv} \\
        ${compound_info_csv} \\
        input/ensembl_reactome_associations.tsv \\
        input/unseen_combinations.tsv \\
        synergy_prediction/train_examples.tsv \\
        synergy_prediction/test_examples.tsv
    """

}



