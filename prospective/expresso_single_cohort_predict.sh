#!/bin/bash

Rscript expresso_prospective_predict.R \
	pooled_models/trastuzumab_tras_target_expresso_pooled_model.rds \
	pooled_models/trastuzumab_tras_target_gene_list.tsv \
	prospec_data/tras/ 


Rscript expresso_prospective_predict.R \
	pooled_models/ICB_pd1mel_target_expresso_pooled_model.rds \
	pooled_models/ICB_pd1mel_target_gene_list.tsv \
	prospec_data/pd1mel/ 

Rscript expresso_prospective_predict.R \
	pooled_models/ICB_pd1oth_target_expresso_pooled_model.rds \
	pooled_models/ICB_pd1oth_target_gene_list.tsv \
	prospec_data/pd1oth/ 


Rscript expresso_prospective_predict.R \
	pooled_models/ICB_icblung_target_expresso_pooled_model.rds \
	pooled_models/ICB_icblung_target_gene_list.tsv \
	prospec_data/icblung/ 

Rscript expresso_prospective_predict.R \
	pooled_models/cyclophos_cyclop_target_expresso_pooled_model.rds \
	pooled_models/cyclophos_cyclop_target_gene_list.tsv \
	prospec_data/cyclop/ 


