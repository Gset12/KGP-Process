setwd("C:/Users/guilh/OneDrive/Documentos/Estatistica/Mestrado/Segundo_Semestre/Inferência Estatística/trab_inf/kgp_projeto")
list.files()        # deve mostrar a pasta kgp
unloadNamespace("kgp")
install.packages("kgp", repos = NULL, type = "source")

library(kgp)
exists("kgp_basis_spec")   # TRUE

setwd("simulacao")
source("simulacao.R", encoding = "UTF-8")
source("resumo.R", encoding = "UTF-8")
  
