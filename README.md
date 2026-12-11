# MeoW

**Bioinformatics pipelines for atmospheric microbiome analysis**

MeoW — набор скриптов для анализа парных ампликонных данных 16S rRNA и ITS, а также shotgun-метагеномов воздуха. Проект включает контроль качества, таксономическое профилирование, оценку разнообразия и предварительный анализ связи микробных сообществ с погодой. Сборка геномов, биннинг, MAGs и функциональная аннотация не входят в текущую версию.

## Содержание

1. [Работа на кластере](#1-работа-на-кластере)
2. [Получение кода и структура](#2-получение-кода-и-структура)
3. [Установка окружений](#3-установка-окружений)
4. [Настройка путей](#4-настройка-путей)
5. [Общие версии ПО](#5-общие-версии-по)
6. [16S rRNA](#6-16s-rrna)
7. [ITS](#7-its)
8. [Shotgun](#8-shotgun)
9. [Метеорологические метаданные](#9-метеорологические-метаданные)
10. [Воспроизводимость и обновление](#10-воспроизводимость-и-обновление)

## 1. Работа на кластере

Исходная среда тестирования — Linux x86_64, CentOS 7, SLURM. На других кластерах имена узлов, разделы очереди, доступные ресурсы и версии системных библиотек могут отличаться.

| Узел | Назначение |
|---|---|
| `sms` (главный, login node) | SSH, управление файлами, Git, отправка заданий SLURM. Вычислительные процессы не запускать. |
| `cn-023` (вычислительный, compute node) | Установка тяжёлых зависимостей, подготовка баз, R/Python, FastQC, DADA2, Kraken2 и остальные вычисления. |

На локальном компьютере откройте терминал (PowerShell в Windows):

```bash
ssh USER@SERVER
```

Замените USER и SERVER на выданные администратором логин и адрес главного узла. На `sms` запросите интерактивную сессию:

```bash
srun -p normal -w cn-023 -c 4 -t 12:00:00 --pty bash
```

| Аргумент | Значение |
|---|---|
| `-p normal` | Раздел очереди normal |
| `-w cn-023` | Конкретный вычислительный узел |
| `-c 4` | Четыре CPU на задачу |
| `-t 12:00:00` | Максимум 12 часов |
| `--pty bash` | Интерактивный Bash |

Если узел занят, можно убрать `-w cn-023`, чтобы SLURM выбрал узел. При необходимости запросите память `--mem` согласно правилам кластера; четыре CPU не гарантируют достаточной RAM для Kraken2. Для полной PlusPFP требуется особенно большой объём памяти и диска. Уточните ресурсы до запуска.

На вычислительном узле:

```bash
hostname
cd ~/airlab/pipeline
```

На главном узле в отдельном SSH-терминале можно контролировать задания:

```bash
squeue -u $USER
squeue -u $USER -o "%.10i %.10P %.10j %.2t %.12M %.12l %.12L %R"
```

`TIME_LEFT` — оставшееся время. `exit` завершает интерактивную сессию; `scancel JOBID` отменяет задание. Не завершайте сессию, пока идут вычисления. Продление лимита зависит от прав и политики SLURM. При истечении времени задача прекращается.

Для длительного запуска без интерактивного терминала на `sms` можно отправить задачу:

```bash
cd ~/airlab/pipeline
sbatch -p normal -c 4 -t 12:00:00 --wrap='bash run_16S.sh all'
```

Для shotgun дополнительно запросите необходимую память. Не запускайте одновременно несколько задач, пишущих в одну директорию результатов.

## 2. Получение кода и структура

На `sms`, только для новой установки (если `~/airlab/pipeline` уже существует, используйте её):

```bash
mkdir -p ~/airlab
cd ~/airlab
git clone https://github.com/s-panish/MeoW.git pipeline
cd pipeline
```

Локальная структура после подготовки данных:

```text
~/airlab/
├── envs/
│   ├── amplicon/
│   ├── bowtie2/
│   └── samtools/
├── bin/                         # fastp 1.4.0
├── Bracken/                     # исходники и сборка Bracken 2.9
├── kraken2-stable/              # исходники Kraken2, тег 2.17.2
├── refdb/human/                  # индекс GRCh38
├── test_16S_ITS_data/             # входные FASTQ ампликонов
├── test_shotgun_data/             # входные FASTQ и метаданные shotgun
└── pipeline/
    ├── README.md
    ├── .gitignore
    ├── run_16S.sh
    ├── run_ITS.sh
    ├── run_shotgun_tax.sh
    ├── scripts_16S/
    ├── scripts_ITS/
    ├── scripts_shotgun/
    ├── metadata/samples_pnas.tsv
    ├── refdb/                    # локальные базы, не в Git
    └── results/                  # демонстрационные и локальные результаты
```

В GitHub хранятся код и выбранные результаты. FASTQ, базы и промежуточные RDS необходимо получить или создать отдельно. Демонстрационные TSV/PNG не заменяют RDS, необходимые для продолжения вычислений. Источник ампликонного примера: [AirLabBcn/microbial-richness-troposphere](https://github.com/AirLabBcn/microbial-richness-troposphere), [PNAS, DOI 10.1073/pnas.2404191121](https://doi.org/10.1073/pnas.2404191121). Точные accession и соответствие FASTQ образцам следует сверять с исходным исследованием; архив MeoW не содержит полного манифеста загрузки исходных данных.

## 3. Установка окружений

Все команды установки выполняйте на вычислительном узле. Если рабочие окружения уже существуют, не переустанавливайте их.

### 3.1 Менеджеры пакетов

В исходной конфигурации использовались Micromamba (`~/tools/bin/micromamba`, история указывает 3.8.0) и системная Conda (`/usr/bin/conda`, 4.6.13). Для нового сервера установите совместимую версию [Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) в указанный путь и используйте доступную Conda. На CentOS 7 учитывайте совместимость с glibc.

```bash
mkdir -p ~/airlab/envs ~/airlab/bin
export MAMBA_ROOT_PREFIX="$HOME/.micromamba"
```

### 3.2 amplicon

Фактическая команда создания от 17.11.2026 (пути сокращены через `~`):

```bash
~/tools/bin/micromamba create -y -p ~/airlab/envs/amplicon \
  -c conda-forge -c bioconda --strict-channel-priority \
  'r-base=4.5.*' r-rmarkdown r-knitr r-yaml r-ggplot2 r-vegan r-dplyr \
  bioconductor-dada2 bioconductor-phyloseq bioconductor-decontam \
  bioconductor-shortread bioconductor-biostrings fastqc multiqc cutadapt pandoc
```

Дополнительная установка JupyterLab и ядра R:

```bash
~/tools/bin/micromamba install -y -p ~/airlab/envs/amplicon \
  -c conda-forge -c bioconda --strict-channel-priority \
  'r-base=4.5.*' jupyterlab r-irkernel
~/tools/bin/micromamba run -p ~/airlab/envs/amplicon \
  Rscript -e 'IRkernel::installspec(user=TRUE, name="airlab-r", displayname="R 4.5 AirLab")'
```

JupyterLab не обязателен для запуска shell-пайплайнов. Команды отражают историю установки, но без explicit-экспорта могут разрешиться в другие версии зависимостей.

### 3.3 bowtie2 и samtools

Фактические команды от 05.12.2026:

```bash
/usr/bin/conda create -p ~/airlab/envs/bowtie2 -c conda-forge -c bioconda --override-channels bowtie2 -y
/usr/bin/conda create -p ~/airlab/envs/samtools -c conda-forge -c bioconda --override-channels samtools -y
```

Получены Bowtie2 2.5.1 (Python 3.10.6, Perl 5.32.1, TBB 2021.7.0) и SAMtools 1.16.1 (HTSlib 1.16). Для новой установки можно зафиксировать `bowtie2=2.5.1` и `samtools=1.16.1` либо использовать explicit-экспорты.

### 3.4 BLAST+ для ITS

Рабочие `blastn` и `makeblastdb` версии 2.9.0+ скопированы из системного `/usr/bin`. Попытки установки через Conda и использования NCBI BLAST+ 2.17.0+ предшествовали этому решению; версия 2.17.0+ была отложена как несовместимая, точная причина не установлена.

На исходном кластере:

```bash
cp -L /usr/bin/blastn ~/airlab/envs/amplicon/bin/
cp -L /usr/bin/makeblastdb ~/airlab/envs/amplicon/bin/
chmod +x ~/airlab/envs/amplicon/bin/{blastn,makeblastdb}
```

На другом сервере сначала убедитесь, что системные файлы имеют нужную версию и совместимы с системой. Эти файлы не входят в экспорт Micromamba.

### 3.5 fastp 1.4.0

```bash
wget https://opengene.org/fastp/fastp.1.4.0 -O ~/airlab/bin/fastp
chmod +x ~/airlab/bin/fastp
```

Готовый исполняемый файл, установлен вне Conda.

### 3.6 Kraken2

Исходный код: тег `2.17.2`, коммит `8c190b1b668825935dbf6dee5f969227dc8269bb`. Установленная программа сообщает `2.17.1`; причина расхождения не установлена. Для повторения используйте зафиксированный коммит исходного дерева; соответствие уже установленного бинарного комплекса этому дереву отдельно не проверялось.

На `sms` получите исходный код:

```bash
cd ~/airlab
git clone --branch 2.17.2 https://github.com/DerrickWood/kraken2.git kraken2-stable
cd kraken2-stable
git checkout 8c190b1b668825935dbf6dee5f969227dc8269bb
```

На вычислительном узле выполните сборку:

```bash
cd ~/airlab/kraken2-stable
./install_kraken2.sh ~/airlab/envs/bowtie2/bin
```

### 3.7 Bracken 2.9

На `sms`:

```bash
cd ~/airlab
git clone --depth 1 --branch v2.9 https://github.com/jenniferlu717/Bracken.git
```

На вычислительном узле (с доступным компилятором и PATH из раздела 4):

```bash
cd ~/airlab/Bracken
bash install_bracken.sh
ln -s ~/airlab/Bracken/bracken ~/airlab/envs/bowtie2/bin/bracken
```

Bracken хранится отдельно; символическая ссылка не заменяет исходную директорию и вспомогательные файлы. Kraken2, Bracken и fastp не входят в Conda-экспорты.

## 4. Настройка путей

### 4.1 PATH

В каждой новой вычислительной сессии:

```bash
export PATH="$HOME/airlab/envs/amplicon/bin:$HOME/airlab/envs/bowtie2/bin:$HOME/airlab/envs/samtools/bin:$HOME/airlab/bin:$PATH"
```

`PATH` — список директорий поиска исполняемых программ; порядок важен. Не требуется одновременно активировать три окружения. При необходимости добавьте эту строку в `~/.bashrc` либо в скрипт задания. Не запускайте анализ на главном узле даже при настроенном PATH.

Проверка на compute node:

```bash
which Rscript python fastqc multiqc cutadapt blastn makeblastdb fastp bowtie2 samtools kraken2 bracken
Rscript --version
python --version
```

### 4.2 Перенос исходного кода на другой аккаунт

В исходных скриптах есть абсолютные пути `/home/panishevasa/airlab`. Для нового пользователя, при сохранении структуры из раздела 2, замените этот префикс на собственный. На `sms` из `~/airlab/pipeline`:

```bash
sed -i "s|/home/panishevasa/airlab|$HOME/airlab|g" \
  run_ITS.sh scripts_16S/common.R scripts_ITS/common.R \
  scripts_ITS/common_2025.R scripts_shotgun/common.py scripts_shotgun/settings.R
```

Не выполняйте замену на исходном аккаунте, если пути уже верны. Не коммитьте персональные пути другого пользователя в общий репозиторий. При другой структуре каталогов измените значения вручную:

| Файл | Настройки |
|---|---|
| `scripts_16S/common.R` | `project_dir`, `raw_dir`, `env_bin`, `taxonomy_ref`, `species_ref` |
| `scripts_ITS/common.R` | `project_dir`, `raw_dir`, `env_bin`, `taxonomy_ref` |
| `scripts_ITS/common_2025.R` | альтернативная конфигурация UNITE |
| `scripts_shotgun/common.py` | `RAW_DIR`, `RESULTS_DIR`, `CFG["host_index"]`, `CFG["kraken_db"]`, `threads`, `bracken_readlen` |
| `scripts_shotgun/settings.R` | `results_dir`, `samples`, `events`, `timezone` |
| `run_*.sh` | PATH и рабочая директория |

В оригинальных `run_16S.sh` и `run_ITS.sh` обнаружен переход на родительский каталог. Если исправление ещё не внесено, выполните один раз:

```bash
sed -i 's|cd "$(dirname "$0")/.."|cd "$(dirname "$0")"|' run_16S.sh run_ITS.sh
```

Все три launcher должны запускаться из корня `pipeline` и переходить в каталог, где сами расположены. Исходный код не поддерживает переменные `MEOW_*` для путей: меняйте конфигурационные файлы, а не только экспорт переменных.

## 5. Общие версии ПО

Версии зафиксированы в отчётах тестовых запусков, а не являются заявлением о минимальных требованиях.

| ПО | Версия | Назначение |
|---|---|---|
| R / Rscript | 4.5.3 | Все три направления: статистика и ампликоны |
| Python | 3.13.18 | Shotgun-скрипты; версия зарегистрирована в shotgun |
| FastQC | 0.13.0 | QC исходных прочтений всех направлений |
| MultiQC | 1.35 | Сводные QC-отчёты |
| phyloseq | 1.54.2 | Объекты сообществ и таксономия |
| vegan | 2.7-5 | Экологическая статистика |
| ggplot2 | 4.0.4 | Графики |
| OpenJDK | 25.0.2 | Java для FastQC |
| Pandoc | 3.14 | Документы |
| JupyterLab / IRkernel | 4.6.6 / 1.3.2 | Интерактивная работа |
| IPython | 9.18.1 | Интерактивный Python |
| rmarkdown / knitr / yaml | 2.32 / 1.52 / 2.3.12 | Вспомогательные R-пакеты |
| dplyr | 1.2.1 | Обработка таблиц |
| Micromamba / Conda | 3.8.0 / 4.6.13 | Менеджеры пакетов (по истории) |
| Bash, Git, SLURM | Не зарегистрированы | Системная инфраструктура |

Расположение программ (относительно `~/airlab/`):

| Директория | Программы |
|---|---|
| `envs/amplicon/bin` | R, Python, FastQC, MultiQC, Cutadapt, BLAST+ 2.9.0+ |
| `envs/bowtie2/bin` | Bowtie2 2.5.1, Kraken2 2.17.1, ссылка на Bracken 2.9 |
| `envs/samtools/bin` | SAMtools 1.16.1 |
| `bin` | fastp 1.4.0 |
| `Bracken` | Bracken 2.9 и вспомогательные файлы |

Источники: [16S versions](results/16S/versions/tool_versions.tsv), [16S sessionInfo](results/16S/versions/sessionInfo.txt), [ITS versions](results/ITS/versions/tool_versions.tsv), [ITS sessionInfo](results/ITS/versions/sessionInfo.txt), [shotgun versions](results/shotgun/tool_versions.tsv).

## 6. 16S rRNA

### 6.1 Входные данные и SILVA

На вычислительном узле:

```bash
cd ~/airlab/pipeline
mkdir -p refdb/silva_v144 ~/airlab/test_16S_ITS_data
```

Входные пары должны называться `S1_1_16S.fastq.gz`, `S1_2_16S.fastq.gz` и т. д. Идентификаторы до суффикса должны присутствовать в [metadata/samples_pnas.tsv](metadata/samples_pnas.tsv). Для новых данных подготовьте собственную таблицу с `sample_id`, `site_type` (если требуется сравнение flight/ground) и фактическими метаданными. Не смешивайте образцы разных запусков.

Из [DADA2 training sets](https://benjjneb.github.io/dada2/training.html) / [SILVA](https://www.arb-silva.de/) получите совместимые с DADA2 файлы версии 144. Поместите их в:

```text
refdb/silva_v144/silva_nr99_v144_toGenus_trainset.fa.gz
refdb/silva_v144/silva_v144_assignSpecies.fa.gz
```

Первый файл — обучающий набор для `assignTaxonomy`, второй — набор для `addSpecies`. Не заменяйте их произвольным FASTA SILVA. Точные URL исходных архивов не зафиксированы; проверьте доступность именно этих файлов. При наличии готовых баз повторное скачивание не нужно.

### 6.2 Версии и этапы

| Этап / аргумент | Скрипт | ПО (версия) | Результат относительно `results/16S/` |
|---|---|---|---|
| `qc` | `00_fastqc.R` | FastQC 0.13.0, MultiQC 1.35 | `fastqc/`, `multiqc/multiqc_report.html` |
| `cutadapt` | `01_cutadapt.R` | Cutadapt 5.2, Biostrings 2.78.0 | `trimmed/`, `cutadapt_retention.tsv` |
| `filter` | `02_filter.R` | DADA2 1.38.0 | `filtered/`, `filter_stats.tsv`, `filter_stats.rds` |
| `dada2` | `03_dada2.R` | DADA2 1.38.0 | `dada2/seqtab_nochim.rds`, `merge_success.tsv`, модели ошибок |
| `taxonomy` | `04_taxonomy.R` | DADA2 1.38.0, SILVA 144, Biostrings 2.78.0, phyloseq 1.54.2 | `taxonomy/`: ASV, таксономия, phyloseq, read tracking |
| `diversity` | `05_diversity.R` | phyloseq 1.54.2, vegan 2.7-5, ggplot2 4.0.4, stats 4.5.3 | `diversity/`: таблицы и графики |
| `weather` | `06_weather.R` | R stats 4.5.3 | `weather/`: Spearman, сводка событий при наличии данных |
| `versions` | `07_versions.R` | R 4.5.3 и CLI | `versions/tool_versions.tsv`, `sessionInfo.txt` |

Общая зависимость `ShortRead` 1.68.0 зарегистрирована в 16S sessionInfo. Все этапы используют настройки `scripts_16S/common.R`.

### 6.3 Параметры и методика

- Праймеры: `CCTACGGGNGGCWGCAG` и `GACTACHVGGGTATCTAATCC`. Cutadapt удаляет праймеры; Biostrings используется для обратных комплементов. Порог пилотного удержания 0.50.
- DADA2: maxEE 2/2, truncLen 0/0, minLen 50, min_reads 100, minOverlap 12, pseudo pooling, seed 139. Модели ошибок, dereplication, denoising, объединение пар, удаление химер consensus.
- SILVA: minBoot 80, `tryRC=FALSE`. Исключаются хлоропласты, митохондрии, небактериальные и не определённые по Domain ASV. Это бактериальный профиль, не объединённый профиль бактерий и архей.
- Разнообразие: Observed ASV, Shannon, Simpson, рарефикация, относительные представленности, Bray–Curtis, Jaccard, PCoA; PERMANOVA и BETADISPER для flight/ground при достаточных данных.
- В текущем 16S коде нет отдельного decontam и автоматического исключения отрицательных контролей. Для низкобиомассных новых данных это ограничение следует устранить до научной интерпретации.

### 6.4 Запуск

На вычислительном узле, с настроенным PATH и базами:

```bash
cd ~/airlab/pipeline
bash run_16S.sh all
```

Или последовательно:

```bash
bash run_16S.sh qc
bash run_16S.sh cutadapt
bash run_16S.sh filter
bash run_16S.sh dada2
bash run_16S.sh taxonomy
bash run_16S.sh diversity
bash run_16S.sh versions
bash run_16S.sh weather
```

`all` не включает weather. Отдельный этап запускайте только при наличии его входных файлов. Логи в `results/16S/logs/`.

### 6.5 Результаты

[MultiQC](results/16S/multiqc/multiqc_report.html) (скачайте HTML и откройте в браузере), [Cutadapt](results/16S/cutadapt_retention.tsv), [фильтрация](results/16S/filter_stats.tsv), [объединение пар](results/16S/dada2/merge_success.tsv), [read tracking](results/16S/taxonomy/read_tracking.tsv), [ASV counts](results/16S/taxonomy/asv_counts_target.tsv), [таксономия](results/16S/taxonomy/taxonomy_target.tsv), [FASTA](results/16S/taxonomy/asv_sequences_all.fasta), [аудит исключений](results/16S/taxonomy/taxonomy_filter_audit.tsv), [alpha diversity](results/16S/diversity/alpha_diversity.tsv), [Bray–Curtis](results/16S/diversity/bray_curtis.tsv), [Jaccard](results/16S/diversity/jaccard.tsv), [PERMANOVA](results/16S/diversity/permanova_flight_ground.txt), [BETADISPER](results/16S/diversity/betadisper_flight_ground.txt).

| Наблюдаемое богатство ASV | Рарефикация |
|---|---|
| ![16S observed](results/16S/diversity/observed_ASVs.png) | ![16S rarefaction](results/16S/diversity/rarefaction_curves.png) |
| **Таксономический состав** | **PCoA** |
| ![16S genus](results/16S/diversity/genus_profiles.png) | ![16S PCoA](results/16S/diversity/pcoa_bray.png) |

## 7. ITS

### 7.1 Входные данные и UNITE

Пары `S1_1_ITS.fastq.gz`, `S1_2_ITS.fastq.gz` в `~/airlab/test_16S_ITS_data`. Метаданные — `metadata/samples_pnas.tsv`; `is_control` должен быть явно указан для каждого образца (TRUE/FALSE).

На вычислительном узле:

```bash
cd ~/airlab/pipeline
mkdir -p refdb/unite_2023_all refdb/unite_v10.0
```

Из [UNITE repository](https://unite.ut.ee/repository.php) получите general FASTA, all eukaryotes, dynamic release 18.07.2023 и распакуйте в `refdb/unite_2023_all/`. Ожидаемый файл `sh_general_release_dynamic_all_18.07.2023.fasta`. Активный `common.R` выбирает первый подходящий `sh_general_release_dynamic*.fasta` рекурсивно: оставьте только требуемый референс. Альтернативная версия 19.02.2025 (`sh_general_release_dynamic_s_all_19.02.2025.fasta`) относится к `refdb/unite_v10.0/` и `common_2025.R`. Точные ссылки на архивы не зафиксированы.

BLAST-индекс вручную создавать не нужно: `05_blast.R` преобразует UNITE FASTA, создаёт `UNITE_blastdb` через makeblastdb и выполняет blastn. Требуется дополнительное дисковое пространство.

### 7.2 Версии и этапы

| Этап | Скрипт | ПО (версия) | Результат относительно `results/ITS/` |
|---|---|---|---|
| `qc` | `00_fastqc.R` | FastQC 0.13.0, MultiQC 1.35 | `fastqc/`, `multiqc/` |
| `cutadapt` | `01_cutadapt.R` | Cutadapt 5.2, Biostrings 2.78.0 | `trimmed/`, `cutadapt_retention.tsv` |
| `filter` | `02_filter.R` | DADA2 1.38.0 | `filtered/`, `filter_stats.tsv`, RDS |
| `dada2` | `03_dada2.R` | DADA2 1.38.0 | `dada2/seqtab_nochim.rds`, `merge_success.tsv` |
| `rdp` | `04_rdp.R` | DADA2 1.38.0, Biostrings 2.78.0, UNITE 2023 | `rdp/rdp_tax.tsv`, `rdp_boot.tsv`, ASV FASTA |
| `blast` | `05_blast.R` | BLASTN / makeblastdb 2.9.0+, Biostrings 2.78.0 | `blast/blast_hits.tsv`, `blast_hits.rds`, индекс |
| `taxonomy` | `06_taxonomy.R` | R 4.5.3, DADA2 1.38.0, phyloseq 1.54.2 | `taxonomy/taxonomy_complete.tsv`, грибные ASV, phyloseq |
| `diversity` | `07_diversity.R` | phyloseq 1.54.2, vegan 2.7-5, ggplot2 4.0.4 | `diversity/` |
| `weather` | `08_weather.R` | R stats 4.5.3 | `weather/` при наличии данных |
| `versions` | `09_versions.R` | R 4.5.3 и CLI | `versions/` |

RDP здесь — алгоритм классификации `dada2::assignTaxonomy`, а не отдельная установленная программа RDP Classifier.

### 7.3 Параметры и методика

- Праймеры `TAGAGGAAGTAAAAGTCGTAA`, `TTYRCTRCGTTCTTCATC`. maxEE 2/2, minLen 50, min_reads 100, minOverlap 12, pseudo pooling. Фиксированное обрезание длины отключено из-за вариабельной длины ITS.
- RDP minBoot 90. BLAST: поиск с e-value 1e-10, до 500 совпадений, один HSP на subject. При итоговой оценке identity ≥99%, query coverage ≥85%, e-value ≤1e-20; near-best — в пределах 10 bitscore от лучшего совпадения.
- Вид принимается при согласовании RDP и однозначного BLAST. Род может быть предварительно восстановлен по BLAST при совпадении семейств и отсутствии рода RDP. Неоднозначные определения сохраняются в аудите.
- Оставляются ASV с `k__Fungi` по RDP90, исключаются контрольные образцы. Исключение бланков не эквивалентно статистическому decontam.
- Разнообразие и метеоанализ аналогичны 16S, но для грибных ASV.

### 7.4 Запуск

```bash
cd ~/airlab/pipeline
bash run_ITS.sh all
```

Поэтапно:

```bash
bash run_ITS.sh qc
bash run_ITS.sh cutadapt
bash run_ITS.sh filter
bash run_ITS.sh dada2
bash run_ITS.sh rdp
bash run_ITS.sh blast
bash run_ITS.sh taxonomy
bash run_ITS.sh diversity
bash run_ITS.sh weather
bash run_ITS.sh versions
```

`all` включает weather. Альтернативный `common_2025.R` автоматически не выбирается; для повторения сравнения необходимо явно настроить используемый `common.R` и отдельные выходные каталоги, не перезаписывая результаты 2023. Наличие сохранённых каталогов `_2025` не означает, что launcher автоматически создаёт их.

### 7.5 Результаты

[MultiQC](results/ITS/multiqc/multiqc_report.html), [read tracking](results/ITS/taxonomy/read_tracking.tsv), [RDP taxonomy](results/ITS/rdp/rdp_tax.tsv), [RDP bootstrap](results/ITS/rdp/rdp_boot.tsv), [полная согласованная таксономия](results/ITS/taxonomy/taxonomy_complete.tsv), [грибные ASV](results/ITS/taxonomy/asv_counts_target.tsv), [FASTA](results/ITS/taxonomy/asv_sequences_all.fasta), [alpha diversity](results/ITS/diversity/alpha_diversity.tsv), [PERMANOVA](results/ITS/diversity/permanova_flight_ground.txt).

| Наблюдаемое богатство ASV | Рарефикация |
|---|---|
| ![ITS observed](results/ITS/diversity/observed_ASVs.png) | ![ITS rarefaction](results/ITS/diversity/rarefaction_curves.png) |
| **Таксономический состав** | **PCoA** |
| ![ITS genus](results/ITS/diversity/genus_profiles.png) | ![ITS PCoA](results/ITS/diversity/pcoa_bray.png) |

Альтернативные результаты: [RDP 2025](results/ITS/rdp_2025/rdp_tax.tsv), [taxonomy 2025](results/ITS/taxonomy_2025/taxonomy_complete.tsv), [diversity 2025](results/ITS/diversity_2025/alpha_diversity.tsv).

## 8. Shotgun

### 8.1 Входные данные

Исходный `common.py` ищет **несжатые** пары `*_R1_001.fastq`, `*_R2_001.fastq` в `~/airlab/test_shotgun_data`. Например `GS_79_S163_R1_001.fastq`. Для `.fastq.gz` необходимо либо распаковать входные данные на вычислительном узле, либо изменить обе функции `samples()` и `raw()` в `common.py` согласованно. Метаданные `samples.tsv` должны содержать `sample_id` и `is_control` (TRUE/FALSE); при отсутствии файла код определяет бланки по `BLANK` в ID, что не заменяет проверенную разметку контролей.

### 8.2 GRCh38 / Bowtie2

Получите FASTA человеческого референса GRCh38 из [NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) или Ensembl. Сохраните информацию о конкретном релизе и контрольной сумме: исходный код фиксирует префикс индекса, но не точную сборку FASTA.

На вычислительном узле после настройки PATH:

```bash
mkdir -p ~/airlab/refdb/human
bowtie2-build --threads 4 /path/to/GRCh38.fa ~/airlab/refdb/human/GRCh38
```

Замените `/path/to/GRCh38.fa` на распакованный FASTA. В `common.py` указывается префикс `~/airlab/refdb/human/GRCh38` (в Python используйте абсолютный путь, не нераскрытый `~`). Индекс содержит файлы `.bt2` или `.bt2l`. Не публикуйте человеческие прочтения.

### 8.3 Kraken2 / Bracken

Используется PlusPFP с датой 2026-10-22 в имени локальной директории. Получите соответствующий архив из [Kraken2 indexes](https://benlangmead.github.io/aws-indexes/k2). URL восстановлен из истории команд; контрольная сумма исходного архива не зарегистрирована. Не подменяйте другую версию без документирования.

```bash
cd ~/airlab/pipeline
mkdir -p refdb/kraken2/k2_pluspfp_20261022
wget -c https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_20261022.tar.gz
tar -xzf k2_pluspfp_20261022.tar.gz -C refdb/kraken2/k2_pluspfp_20261022
```

В целевой директории должны непосредственно находиться `hash.k2d`, `opts.k2d`, `taxo.k2d` и совместимый `database150mers.kmer_distrib` для Bracken. Если архив содержит вложенную директорию, скорректируйте `kraken_db`. Исходная база занимала порядка 270 ГБ в распакованном виде; нужен запас под архив и результаты. Если распределение Bracken отсутствует, потребуется совместимая исходная библиотека и `bracken-build` ([документация](https://github.com/jenniferlu717/Bracken)); одного готового индекса может быть недостаточно. Код использует длину 150 bp и уровень S (species).

### 8.4 Версии и этапы

| Этап | Скрипт | ПО (версия) | Результат относительно `results/shotgun/` |
|---|---|---|---|
| `qc` | `00_fastqc.py` | Python 3.13.18, FastQC 0.13.0, MultiQC 1.35 | `fastqc/`, `multiqc/` |
| `fastp` | `01_fastp.py` | Python, fastp 1.4.0 | `fastp/`: FASTQ, HTML, JSON |
| `host` | `02_host.py` | Python, Bowtie2 2.5.1, SAMtools 1.16.1, GRCh38 | `hostfree/`: пары без host |
| `kraken` | `03_kraken.py` | Python, Kraken2 2.17.1, PlusPFP | `kraken2/*.kreport` |
| `bracken` | `04_bracken.py` | Python, Bracken 2.9 | `bracken/*.bracken`, `*.kreport` |
| `profiles` | `05_profiles.py` | Python 3.13.18, стандартный csv | `bracken_species_counts.tsv`, `bracken_taxonomy.tsv` |
| `validate` | `09_validate.py` | Python 3.13.18 | Проверка согласованности таблиц, вывод в терминал |
| `versions` | `10_versions.py` | Python, R и CLI | `tool_versions.tsv` |
| `decontam` | `06_decontam.R` | R 4.5.3, phyloseq 1.54.2, decontam 1.30.0 | `counts_clean.tsv`, `taxonomy_clean.tsv`, scores, бланки, RDS |
| `diversity` | `07_diversity.R` | phyloseq 1.54.2, vegan 2.7-5, ggplot2 4.0.4 | `diversity/` |
| `diversity_microbes` | `07_diversity_microbes.R` | те же R-пакеты | `diversity_microbes/` |
| `weather` | `08_weather.R` | vegan 2.7-5, R stats 4.5.3 | таблицы событий и статистики в корне shotgun |

### 8.5 Методика

- fastp: автоматическое обнаружение адаптеров парных прочтений; прочие параметры по умолчанию fastp.
- Bowtie2 `--very-sensitive`; SAMtools `view -f 12 -F 0x900` оставляет пары, где оба прочтения не картируются, исключает secondary/supplementary alignments. `collate` и `fastq` восстанавливают пары; временный BAM удаляется.
- Kraken2 классифицирует пары; сохраняет сводные отчёты, не индивидуальные назначения. Bracken оценивает численность видов (не ASV).
- decontam: prevalence, threshold 0.5, минимум два контроля и два биологических образца. При недостатке контролей классификация контаминантов пропускается. Бланки сохраняются отдельно и исключаются из итогового phyloseq.
- Diversity: Observed, Shannon, Simpson, Pielou, относительные профили Phylum/Family/Genus/Species, Bray–Curtis, Jaccard, PCoA, NMDS при достаточности данных. `diversity_microbes` ограничивает анализ бактериями и археями по списку Kingdom в коде; это не все микроорганизмы (грибы не входят).

### 8.6 Запуск

На вычислительном узле с достаточной RAM:

```bash
cd ~/airlab/pipeline
bash run_shotgun_tax.sh all
```

Или поэтапно:

```bash
bash run_shotgun_tax.sh qc
bash run_shotgun_tax.sh fastp
bash run_shotgun_tax.sh host
bash run_shotgun_tax.sh kraken
bash run_shotgun_tax.sh bracken
bash run_shotgun_tax.sh profiles
bash run_shotgun_tax.sh validate
bash run_shotgun_tax.sh versions
bash run_shotgun_tax.sh decontam
bash run_shotgun_tax.sh diversity
bash run_shotgun_tax.sh diversity_microbes
bash run_shotgun_tax.sh weather
```

`all` не включает weather. `CFG["threads"]` по умолчанию 4, согласуйте с выделенными CPU. Для одного образца, например:

```bash
bash run_shotgun_tax.sh fastp GS_79_S163
```

Этапы fastp/host/kraken/bracken пропускают уже существующие непустые результаты. `FORCE=1 bash run_shotgun_tax.sh fastp GS_79_S163` повторяет этап; после изменения входов повторите и зависимые этапы. Общие профили и статистику выполняйте после обработки всех образцов. QC в исходном скрипте обрабатывает все найденные образцы.

**Известная ошибка weather:** `08_weather.R` читает `alpha_diversity.tsv` и `relative_genus.tsv` из корня `results/shotgun`, но `07_diversity.R` записывает их в `diversity/`. Перед метеоанализом исправьте в `08_weather.R` соответствующие вызовы на `file.path(out, "diversity", "alpha_diversity.tsv")` и `file.path(out, "diversity", "relative_genus.tsv")`. Не подставляйте таблицы из `diversity_microbes/` без согласования набора таксонов с `counts_clean.tsv`. Этот README не изменяет код автоматически.

### 8.7 Результаты

[MultiQC](results/shotgun/multiqc/multiqc_report.html), [fastp](results/shotgun/fastp/), [Kraken2](results/shotgun/kraken2/), [Bracken](results/shotgun/bracken/), [species counts](results/shotgun/bracken_species_counts.tsv), [taxonomy](results/shotgun/bracken_taxonomy.tsv), [blank counts](results/shotgun/blank_species_counts.tsv), [decontam scores](results/shotgun/decontam_scores.tsv), [clean counts](results/shotgun/counts_clean.tsv), [clean taxonomy](results/shotgun/taxonomy_clean.tsv), [alpha diversity](results/shotgun/diversity/alpha_diversity.tsv), [microbial alpha diversity](results/shotgun/diversity_microbes/alpha_diversity.tsv).

| PCoA всех сохранённых таксонов | PCoA бактерий и архей |
|---|---|
| ![Shotgun PCoA](results/shotgun/diversity/pcoa.png) | ![Microbial PCoA](results/shotgun/diversity_microbes/pcoa.png) |

## 9. Метеорологические метаданные

Ампликоны читают `metadata/samples_pnas.tsv`, shotgun — `~/airlab/test_shotgun_data/samples.tsv` и `extreme_events.tsv`. TSV с заголовком, одна строка на образец/событие. Пропуски обозначаются `NA`, не нулём.

| Поле образца | Значение |
|---|---|
| `sample_id` | Уникальный ID, совпадающий с FASTQ |
| `is_control` | TRUE/FALSE |
| `site_type` | flight/ground для тестовых ампликонов |
| `site_id` | Точка отбора |
| `datetime_start`, `datetime_end` | Реальный интервал экспозиции, `YYYY-MM-DDTHH:MM` |
| `extreme_event` | TRUE/FALSE для ампликонного сравнения |
| `temp_c`, `rh_pct` | Температура °C, относительная влажность % |
| `wind_ms`, `precip_mm` | Скорость ветра м/с, сумма осадков мм |
| `pressure_hpa`, `pm25`, `pm10` | Давление гПа, концентрации частиц (фиксируйте единицы, например мкг/м³) |
| `season`, `extraction_batch`, `library_batch` | Сезон и технические факторы, если доступны |

Таблица событий shotgun:

```text
event_id    event_type    site_id    start    end
```

Используйте табуляцию, реальные значения и единый часовой пояс (`Europe/Moscow` по умолчанию в settings.R). `site_id=ALL` обозначает событие для всех точек. Для трёхдневной экспозиции фильтра агрегируйте метеопараметры по фактическому интервалу отбора: средние, экстремумы и суммы по смыслу показателя. Код не загружает и не агрегирует почасовую погоду автоматически.

16S/ITS: Spearman между Shannon и метеофакторами (минимум 8 полных пар и 3 уникальных значения предиктора), BH-коррекция, описательная сводка Shannon для `extreme_event`. Выходы `weather/weather_shannon_spearman.tsv`, `weather/event_shannon_summary.tsv` условны.

Shotgun: сопоставление интервалов с событиями и группами background/during/post (окна 24 и 72 часа), PERMANOVA, BETADISPER, Hellinger-RDA, регрессия Shannon и поисковые корреляции родов с погодой при достаточности данных. Выходы: `metadata_with_events.tsv`, `permanova_events.tsv`, `betadisper_events.tsv`, `weather_rda_tests.tsv`, `shannon_weather_regression.tsv`, `taxa_weather_correlations_exploratory.tsv`, `weather_analysis_status.tsv` (в корне результатов shotgun). Не все файлы создаются при недостатке наблюдений. Перед запуском исправьте пути из раздела 8.6.

Демонстрационные результаты не содержат завершённого метеоанализа. Пересечение события с трёхдневным интервалом отбора не позволяет установить мгновенный эффект или причинную связь; фон, событие и восстановление требуют соответствующего дизайна отбора и учёта смешивающих факторов.

## 10. Воспроизводимость и обновление

На `sms` сохраните фактические спецификации и историю установки:

```bash
cd ~/airlab/pipeline
mkdir -p environments
~/tools/bin/micromamba list -p ~/airlab/envs/amplicon --explicit > environments/amplicon_explicit.txt
/usr/bin/conda list -p ~/airlab/envs/bowtie2 --explicit > environments/bowtie2_explicit.txt
/usr/bin/conda list -p ~/airlab/envs/samtools --explicit > environments/samtools_explicit.txt
for env in amplicon bowtie2 samtools; do
  cp ~/airlab/envs/$env/conda-meta/history environments/${env}_history.txt
done
```

После проверки файлов на отсутствие приватных URL и токенов их можно добавить в Git. Наличие экспортов в репозитории пока не подтверждено. Для восстановления на совместимой Linux x86_64 платформе используйте на вычислительном узле:

```bash
~/tools/bin/micromamba create -y -p ~/airlab/envs/amplicon --file environments/amplicon_explicit.txt
/usr/bin/conda create -y -p ~/airlab/envs/bowtie2 --file environments/bowtie2_explicit.txt
/usr/bin/conda create -y -p ~/airlab/envs/samtools --file environments/samtools_explicit.txt
```

Это альтернатива созданию окружений по разделам 3.2–3.3, а не дополнительный этап. После восстановления отдельно установите BLAST+, fastp, Kraken2 и Bracken по разделам 3.4–3.7. Explicit-экспорт не включает вручную добавленные файлы и может не охватывать пакеты, установленные отдельно через R или pip. Для баз сохраните источник, дату, имена и SHA256. Для FASTQ сохраните accession/manifest и соответствие ID. Фиксируйте параметры и commit SHA каждого анализа.

На главном узле `sms` для обновления репозитория:

```bash
cd ~/airlab/pipeline
git add README.md
git commit -m "Document MeoW pipelines and HPC setup"
git push
```

Для других изменений добавляйте конкретные файлы по имени. Не используйте `git add .`: базы, промежуточные результаты и MAGs не должны попадать в репозиторий. Перед публикацией новых данных согласуйте разрешение на их распространение. GitHub-репозиторий содержит демонстрационные результаты, а не полный архив вычислений.

### Ограничения текущей версии

- Документация основана на исходных скриптах, отчётах о версиях, истории Conda/Micromamba и командах оболочки; установка с нуля и полное повторное вычисление на новом кластере не проверены.
- История установки и версия Java восстановлены; содержимое explicit-экспортов и контрольные суммы баз пока не подтверждены.
- Исправления путей launcher и shotgun weather описаны выше; их необходимо применить, если они ещё не внесены.
- Примеры результатов показывают выходные форматы, но не подтверждают научную валидность всех выводов. Для новых низкобиомассных образцов необходимы контроли и проверка контаминации.
- MAGs, резистом и функциональная аннотация не включены.
