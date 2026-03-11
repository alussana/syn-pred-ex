#!/usr/bin/env nextflow

nextflow.enable.dsl=2


/*
perform cross validation on training data with logistic regression and xgboost
*/
process cross_validate {

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.tsv",
        mode: 'copy'

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.pdf",
        mode: 'copy'

    input:
        path "input/train_df.tsv"

    output:
        path 'synergy_prediction/*.tsv'
        path 'synergy_prediction/*.pdf'

    script:
    """
    export MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    
    mkdir -p synergy_prediction
    mkdir -p \$MPLCONFIGDIR

    cross_validate.py \\
        input/train_df.tsv \\
        synergy_prediction/
    """

}


/*
fit logistic regression and predict unseen combinations
*/
process logistic_regression {

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.tsv",
        mode: 'copy'

    input:
        path "input/train_df.tsv"
        path "input/test_df.tsv"

    output:
        path 'synergy_prediction/*.tsv'

    script:
    """    
    mkdir -p synergy_prediction

    logistic_regression.py \\
        input/train_df.tsv \\
        input/test_df.tsv \\
        > synergy_prediction/logistic_regression.tsv
    """

}


/*
fit xgboost and predict unseen combinations
*/
process xgb {

    publishDir "${out_dir}",
        pattern: "synergy_prediction/*.tsv",
        mode: 'copy'

    input:
        path "input/train_df.tsv"
        path "input/test_df.tsv"

    output:
        path 'synergy_prediction/*.tsv'

    script:
    """    
    mkdir -p synergy_prediction

    xgb.py \\
        input/train_df.tsv \\
        input/test_df.tsv \\
        > synergy_prediction/xgboost.tsv
    """

}
