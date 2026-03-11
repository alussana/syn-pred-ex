#!/usr/bin/env nextflow

nextflow.enable.dsl=2


include { dl_human_ids } from './modules/uniprot'
include { IDa2uniprot2IDb } from './modules/uniprot'
include { IDa2uniprot2IDb as IDa2uniprot2IDb_ } from './modules/uniprot'
include { IDa2uniprot2IDb as IDa2uniprot2IDb__ } from './modules/uniprot'

include { dl_reactome } from './modules/reactome'
include { get_reactome_human_leaf_nodes } from './modules/reactome'
include { get_ensembl_reactome_associations } from './modules/reactome'

include { data_summary } from './modules/dataset'
include { find_unseen_combinations } from './modules/dataset'
include { make_examples } from './modules/dataset'

include { cross_validate } from './modules/models'
include { logistic_regression } from './modules/models'
include { xgb } from './modules/models'

include { publish } from './modules/utils'
include { split } from './modules/utils'
include { concatenate } from './modules/utils'
include { translate } from './modules/utils'


workflow UNIPROT {

    main:
        idmapping = dl_human_ids()

        dict_chembl = IDa2uniprot2IDb( idmapping,
                                       'Ensembl',
                                       'ChEMBL' )

        dict_hgnc = IDa2uniprot2IDb_( idmapping,
                                      'Ensembl',
                                      'Gene_Name' )

        dict_synonyms = IDa2uniprot2IDb__( idmapping,
                                           'Gene_Synonym',
                                           'Gene_Name' )

    emit:
        dict_chembl
        dict_hgnc
        dict_synonyms

}


workflow REACTOME {

    take:
        dict

    main:
        reactome = dl_reactome()

        pathway_ids = reactome.pathway_ids
        hierarchy = reactome.hierarchy
        uniprot_ids = reactome.uniprot_ids

        leaf_nodes = get_reactome_human_leaf_nodes( hierarchy, pathway_ids )

        ensembl_reactome_associations = get_ensembl_reactome_associations( uniprot_ids, leaf_nodes )

        ensembl_reactome_associations = translate( dict, ensembl_reactome_associations )

        publish( ensembl_reactome_associations,
                 "databases/reactome/human_leaf_nodes_ensembl_reactome_associations_tr.tsv" )

    emit:
        ensembl_reactome_associations

                
}


workflow PREPARE_DATASET {

    take:
        dict_synonyms
        ensembl_reactome_associations


    main:
        meta = data_summary()
        compound_names = meta.compound_names
        target_names = meta.targets_chembl
        targets_symbol = meta.targets_symbol

        targets_symbol = translate( dict_synonyms, targets_symbol )
        publish( targets_symbol, "data_summary_statistics/targets_symbol_translated.txt" )

        unseen_combinations = find_unseen_combinations( compound_names ).unseen_combinations

        dataset = make_examples( ensembl_reactome_associations, unseen_combinations )
        train_df = dataset.train_df
        test_df = dataset.test_df

    emit:
        compound_names
        target_names
        targets_symbol
        train_df
        test_df

}


workflow FIT_AND_PREDICT {

    take:
        train_df
        test_df

    main:
        cross_validate( train_df )
        logistic_regression( train_df, test_df )
        xgb( train_df, test_df )

} 


workflow PUBLISH_CONFIG {

    main:
        config_ch = Channel.fromPath("${projectDir}/nextflow.config")
        val_ch = Channel.of('workflow/nextflow.config')
        
        publish( config_ch, val_ch )

}


workflow {

    uniprot = UNIPROT()
    dict_chembl = uniprot.dict_chembl
    dict_hgnc = uniprot.dict_hgnc
    dict_synonyms = uniprot.dict_synonyms

    reactome = REACTOME( dict_chembl )

    data = PREPARE_DATASET( dict_synonyms, reactome )

    FIT_AND_PREDICT( data.train_df, data.test_df )

    PUBLISH_CONFIG()

}