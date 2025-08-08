# Mapa Delta

Este repositório automatiza a geração de mapas com malhas geodésicas (hexágonos e pentágonos) em diferentes projeções. São geradas três imagens em alta qualidade:

* **Projeção Robinson**
* **Projeção Equirectangular (Plate&nbsp;Carrée)**
* **Projeção Lambert Azimuthal Equal Area (Polo&nbsp;Norte)**

As imagens são criadas por um workflow do GitHub Actions e publicadas automaticamente em GitHub Pages.

Para ver o resultado, visite o endereço:

```
https://cidadao24.github.io/Mapa-Delta/
```

## Como funciona

O script `scripts/build_maps.py` gera as três figuras a partir dos dados do Natural Earth (Admin 0 Countries, resolução 110m). A malha é construída subdividindo um icosaedro, rotacionando-o para que haja um pentágono sobre o Polo Norte e convertendo a malha para as projeções desejadas. Continentes aparecem em verde, oceanos em azul e as linhas da malha em vermelho.

O workflow automatiza o processo de download dos dados do Natural Earth, instalação das dependências e criação das figuras. Sempre que ocorrer um *push* na branch `main`, uma nova versão das imagens é gerada e publicada em **GitHub Pages**.

## Licença

Este projeto está licenciado sob a licença MIT. Consulte o arquivo `LICENSE` para mais detalhes.