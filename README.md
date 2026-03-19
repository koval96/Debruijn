# HW2 — граф де Брейна

## Реализация

Файл: `debruijn_analysis.py`.

Сделано:
- чтение FASTA/FASTQ через Biopython SeqIO;
- построение графа де Брейна (`k`-меры в вершинах, `(k+1)`-меры в ребрах, покрытие на ребрах);
- сжатие линейных путей;
- очистка графа (короткие tips, низкое покрытие);
- экспорт контигов в FASTA;
- экспорт графа в GFA1;
- сохранение метрик в `summary.json`.

## Запуск

Установка зависимости:

python3 -m pip install biopython

Референс:

python3 debruijn_analysis.py \
  --input ecoli_1k.fna \
  --out-dir results_reference \
  --k 15 21 31 41

Прочтения:

python3 debruijn_analysis.py \
  --input ecoli_reads.fastq \
  --out-dir results_reads \
  --k 15 21 31 41 \
  --clean --min-coverage 2 --tip-len 3 \
  --save-filtered-reads

## Результаты

Для каждого `k`:
- `graph_pre_clean.gfa`
- `contigs_pre_clean.fasta`
- `graph_post_clean.gfa` и `contigs_post_clean.fasta` (если включена очистка)
- `filtered_reads.fasta` (если `--save-filtered-reads`)

Сводка метрик: `results_reference/summary.json`, `results_reads/summary.json`.

## Краткий анализ

Референс:
- при росте `k` граф упрощается;
- для `k=31` и `k=41` структура почти не меняется.

Прочтения:
- без очистки граф фрагментирован;
- после очистки число ребер резко уменьшается;
- на этих данных баланс по структуре получился около `k=21..31`.
