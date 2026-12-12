<div style="text-align: justify;">

Como meu projeto não é voltado para análise de dados, e sim engenharia de software, decidi criar uma ferramenta que se associa ao meu projeto de mestrado.  Meu projeto envolve a atualização e expansão do programa TaxonTree, que é uma ferramenta para busca de genes ortólogos utilizando o pipeline tradicional para descoberta de genes ortólogos (BLAST, Alinhamento Múltiplo, Trimagem e Inferência filogenética).  A partir da árvore, o programa controi uma filogenia anotada com base na taxonomia de cada sequência, anotando tanto folhas quanto nós internos para evidenciar LCAs (Lowest Common Ancestors).


A partir da árvore, o usuário então seria capaz de identificar nós internos que poderiam ser duplicações de genes e constituiriam famílias gênicas. A ideia do programa smartree é justamente automatizar a identificação dos nós onde houve duplicação.  Para isso, já foram pensadas algumas soluções, uma delas é o uso simples da sobreposição de espécies entre os filhos de um mesmo nó (detecção de parálogos). Outra solução seria a comparação de último ancestral entre um possível nó de duplicação (se forem famílias parálogas elas compartilham o mesmo ancestral comum). No entanto, essas soluções são sensíveis a eventos de perda/ganho em algumas espécies, o que pode afetar tanto LCA quanto sobreposição de espécies. Por isso achei mais promissor aplicar modelos de machine learning para aprender o padrão de duplicação e filtar o eventual ruído de perda/ganho. 

O primeiro que pensei foi um modelo de HMM, pensando nos nós como estados, suas métricas de LCA, sopreposição, distância da raiz etc. como emissões e duplicação/especiação como estados ocultos. No entanto, HMM é mais útil para sequências lineares, ainda assim decidi implemenar e pedi ajuda pro Claude linearizar as árvores de melhor forma pro modelo. Outro modelo que achei legal testar for as redes neurais baseadas em grafos, que são melhores pra lidar com estruturas de árvore. Por fim também testei com descida de gradiente, porque a implementação é simples e bem rápida (dados tabulares), tentei adaptar para a estrutura de árvore passando como preditores os dados de nós pais, filhos e irmãos, para dar contexto para o modelo. Os dados que usei para treinar e testar os modelos vieram da base de dados do TreeFam, que contém famílias gênicas anotadas manualmente. Quis evitar o uso de bancos de dados gerados via pipelines automáticos (OMA, Orthofinder, etc.) para que o modelo não aprendesse os padrões dos pipelines. O programa tem como ideia o uso via terminal e possui flags para definir modelos, parametros e entrada, ele precisa de umas bases de dados meio pesadas para extrair LCA.

Aqui está uma linha para instalar as dependências do smartree:



```
pip install -r requirements.txt
```

Para usar o programa, eu configurei ele para rodar automaticamente com meus diretórios, mas você pode alterar os diretórios com as flags

```
--workdir <diretório de trabalho com as árvores no formato phyloxml (o formato do TreeFam)> 
--model <modelo a ser usado [hmm, gnn, lgbm(gradiente), rule(usando só a regras de LCA e sobreposição)]>
--taxallnomy <diretório do taxallnomy (base de dados com uma árvore taxonômica balanceada que uso pra extrair LCA)>
--tax-map <diretório do tax-map (base de dados do taxallnomy a relação taxid/nível taxonômico/nome comum)>
```

Essas são as flags essenciais, as demais são visualizaveis com --help e são voltadas para os parâmetros dos modelos (seed, épocas, etc.).

Os resultados que obtive com testes
```
=== rule ===
test nodes 22739  duplication rate 0.148
AUPRC 0.6878   ROC-AUC 0.8191   F1 0.7775 (threshold 1.000 from val)

=== hmm ===
test nodes 22739  duplication rate 0.148
AUPRC 0.7640   ROC-AUC 0.8601   F1 0.7497 (threshold 0.765 from val)

=== lgbm ===
test nodes 22739  duplication rate 0.148
AUPRC 0.9262   ROC-AUC 0.9759   F1 0.8502 (threshold 0.409 from val)

=== gnn === (100 épocas, 4)
test nodes 22739  duplication rate 0.148
AUPRC 0.9099   ROC-AUC 0.9702   F1 0.8331 (threshold 0.505 from val)
```
Surpreendentemente o LGBM se saiu bem comparado ao modelo muito mais complexo que é o GNN. Não esperava que o HMM fosse tão ruim assim, mas é o que é. Enquanto a regra simples conseguiu acertar até que um grande número de casos, mas deve ter se confundido nos mais díficeis (mais perda/ganho)

Acho que os próximos passos é criar um dataset de validação com algumas árvores que eu mesmo anotar, e trabalhar para conseguir converter o resultado do modelo em uma anotação na árvore, com score de confiança (.nexus).

</div>
