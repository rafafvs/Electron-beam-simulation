O programa funciona todo. As unicas alterações entre o nosso código e o esquema
inicial suposto é a adição de uma booleana correspondente à adição de imagens
a uma animação gif (para maior flexibilidade, assim podem ser geradas animações
sem ter de guardar muitos MB de ficheiros); e a adição de argumentos à função
main, como explicado em baixo, para correr a shell script disponibilizada.

Para compilar, usar a Makefile na pasta obj como costume, com o comando "make".

Para executar, escrever "[path]/main [t] [L]", em que [path] é o path para o
ficheiro main na pasta bin em PROJETO, [t] o tempo (em unidades normalizadas)
de simulação e [L] o comprimento do sistema. A não atribuição destes argumentos
irá executar com t=60 e L=50. Os ficheiros serão gerados na pasta corrente.

Em alternativa (recomendada), usar a shell script "runpic" disponibilizada.
Seguir as instruções nesta de como a alterar a gosto, para poderem ser
executadas de seguida várias simulações e ser criada uma pasta para os ficheiros
de cada uma.
Para executar a shell script, escrever na linha de comandos "./runpic"
