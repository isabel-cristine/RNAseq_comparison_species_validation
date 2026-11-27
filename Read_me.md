# RNA-seq Species Validation
This repository presents a hypothetical study on the feasibility of in silico separation of RNA sequences originating from two distinct species, assuming a scenario in which both were sequenced together in a single pool, without the use of individual barcodes.
## Objetivo

Esse projeto teve como objetivo avaliar se reads de RNA-seq provenientes de *Mus musculus* e *Macaca mulatta*, presentes em uma mesma amostra e sem barcodes específicos de espécie, podem ser separados computacionalmente a partir de um transcriptoma combinado.

A validação foi realizada *in silico*. Reads de 150 pb foram simulados a partir de transcriptomas de referência, mantendo conhecida a espécie, o gene e o transcrito de origem de cada read. Em seguida, os reads foram alinhados contra um transcriptoma combinado de rato e macaco, permitindo comparar a classificação computacional com o *ground truth* da simulação.

Os reads foram classificados em quatro categorias:

* `correct`: alinhamentos compatíveis exclusivamente com a espécie verdadeira;
* `ambiguous`: existência de alinhamentos compatíveis com as duas espécies;
* `incorrect`: alinhamentos exclusivamente para a espécie errada;
* `unmapped`: ausência de alinhamento.

Além da avaliação global, o projeto investigou especificamente genes relacionados à angiogênese para determinar se reads provenientes desses genes podem ser separados entre  rato e macaco ou se apresentam ambiguidade elevada interespecífica.

Os transcriptomas e transcriptoma combinado da pasta 03_reference não foram uppados devido ao tamanho, tais arquivos devem ser baixados no Ensembl [ Mmul_10 para Mus musculus e GRCm39 para Macaca mulatta ] e concatenados localmente em 02_reference/ antes de seguir pipeline a seguir:

Scripts e Função:
* `01_build_database.py` - Constrói o banco SQLite a partir dos transcriptomas FASTA. (necessário ter os transcriptomas baixados)
* `02_build_ortholog_tables.py` - Seleciona pares de genes ortólogos e reúne seus transcritos. 
* `03_simulate_reads.py` - Simula reads a partir dos transcritos selecionados. 
* `04_export_reads.py` - Exporta os reads em FASTQ e registra sua origem verdadeira. 
* `05_compare_reads.py` - Compara os alinhamentos com a origem verdadeira e classifica os reads. 
* `06_analyze_angiogenesis_truth.py` - Analisa a classificação dos reads originados de genes relacionados à angiogênese, usando o *ground truth*. 
* `07_make_angiogenesis_table.py` - Organiza os resultados por gene, colocando as duas espécies lado a lado. 
* `08_analyze_angiogenesis_table.py` - Acrescenta categorias qualitativas de discriminação e ambiguidade. 
* `09_analyze_angiogenesis_isoforms_truth.py` - Analisa a classificação no nível das isoformas verdadeiras e resume os resultados por gene. 
* `build_transcript_index.py` - Gera uma tabela auxiliar com identificadores de transcritos, genes e comprimentos. 


## Estrutura final do projeto:

RNAseq_species_validation/
##├── 01_scripts/
###│   ├── 01_build_database.py
###│   ├──02_build_ortholog_tables.py
###│   ├──03_simulate_reads.py
###│   ├──04_export_reads.py
###│   ├──05_compare_reads.py
###│   ├──06_analyze_angiogenesis_truth.py
###│   ├──07_make_angiogenesis_table.py
###│   ├──08_analyze_angiogenesis_table.py
###│   ├──09_analyze_angiogenesis_isoforms_truth.py
###│   └──build_transcript_index.py
##├── 02_reference/
###│   ├── combined_transcriptome.fa
###│   ├── orthologs_high_confidence.tsv
##│   ├── macaque/
###│   │   └── Macaca_mulatta.Mmul_10.cdna.all.fa
##│   └── mouse/
###│       └── Mus_musculus.GRCm39.cdna.all.fa
##├── 03_database/
###│   └── rna_species_validation.db
##├── 04_reads/
###│   ├── mixed_reads.fastq.gz
###│   └── read_truth.tsv.gz
##├── 05_alignment/
##│   ├── alignment/
###│   │   └── aligned.bam
###│   │   └── aligned.bai
##├── 07_results/
###│   ├── read_classification.tsv
###│   ├── angiogenesis_gene_summary.tsv
###│   ├── angiogenesis_transcript_summary.tsv
###│   ├── angiogenesis_gene_summary_bilateral.tsv
###│   ├── angiogenesis_transcript_summary_bilateral.tsv
###│   ├── angiogenesis_truth_summary_bilateral.tsv
###│   ├── angiogenesis_comparative_table.csv
###│   └── angiogenesis_analytical_table.csv
##└── Read_me.md
