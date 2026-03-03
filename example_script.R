library(tidyverse)

tpm <- read_rds('data/cell_line_rsem/cell_line_tpm.RDS')


tpm %>% 
  filter(gene_name == 'SOX9') %>%
  filter(sample_type == 'Cell Line') %>%
  ggplot(aes(x = reorder(sample_id, TPM), y = log10(TPM))) +
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  labs(title = 'SOX9 expression')


tpm %>%
  filter(gene_name %in% c('ZNF385B', 'CA3', 'WWP2')) %>%
  filter(sample_type == 'Cell Line') %>%
  group_by(sample_id, gene_name) %>%
  summarize(mean_TPM = mean(log10(TPM + 1))) %>%
  ggplot(aes(x = reorder(sample_id, mean_TPM, min), y = mean_TPM)) +
  geom_boxplot() +
  geom_point() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  labs(title = 'ZNF385B, CA3, WWP2 expression for each cell line')
