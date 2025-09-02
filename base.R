library(tableone)

table = CreateTableOne(data = d2,strata = 'cirtotal',addOverall = TRUE,
                       vars = c('age','sex','ethnic','BMI','WC','smoke','drinkconti','hyper','Diabetes','AST','ALT','Platelet'
                                ,'Glucose','TG','GGT','HDL','clivdgrp','fib4','apri','IGFBP7'),
                       factorVars = c('sex','ethnic','smoke','hyper','Diabetes'),testNonNormal = c('drinkconti','AST','ALT','Glucose','TG','GGT','fib4','apri'))

export = print(table, showAllLevels = TRUE,quote = FALSE, noSpaces = TRUE, printToggle = FALSE)
colnames(d2)
write.csv(export, file = "C:\\Users\\LENOVO\\Desktop\\aldbase.CSV")
