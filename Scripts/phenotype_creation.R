## Phenotype file creation script

install.packages("tidyverse")
library(tidyverse)

joined_table <- read.csv("Data/joined_table_analysis.csv")


free_dimer <- joined_table %>%
  select(eid, dimer2, age_at_assessment_0, sex)

# Count NA values per column
free_dimer %>% 
  summarise(across(everything(), ~ sum(is.na(.))))

# Use specific column names/order for phenotype file
free_dimer <- free_dimer %>%
  mutate(FID = eid,
         IID = eid,
         dimer2 = (dimer2 - min(dimer2))/(max(dimer2)-min(dimer2))) %>%
  select(FID, IID, dimer2, age_at_assessment_0, sex)

# Save file
write.table(
  free_dimer,
  file = "Data/free_dimer.phe",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
