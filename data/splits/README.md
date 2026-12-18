# Train and test splits

The experiments use 20 splits per dataset, numbered 0 through 19. Each split has 300 training examples and 500 test examples. Match the training and test files by dataset name and split number. The order of examples within each file matters.

## Benchmark files

The [experiment script](../../code/real_data/coupling_experiment.R) reads these LIBSVM files from the repository root. For example, split 0 for Dry Bean uses [train/drybean.scale-0](train/drybean.scale-0) and [test/drybean.scale.t-0](test/drybean.scale.t-0). The first field of each row is the class label. The remaining fields are one-based feature indices and scaled values in the form `index:value`. Omitted features have value zero.

| File prefix | Classes | Data source | License for these splits |
| --- | ---: | --- | --- |
| `drybean` | 5 | [Dry Bean](https://doi.org/10.24432/C50S4B), M. Koklu and I. A. Özkan, UCI, 2020 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `satimage` | 6 | [Statlog (Landsat Satellite)](https://doi.org/10.24432/C55887), A. Srinivasan, UCI, 1993 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `segment` | 7 | [Image Segmentation](https://doi.org/10.24432/C5GP4N), UCI, 1990 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| `mnist` | 10 | [MNIST](https://www.tensorflow.org/api_docs/python/tf/keras/datasets/mnist/load_data), © Yann LeCun and Corinna Cortes, derived from NIST | [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) |
| `letter` | 26 | [Letter Recognition](https://doi.org/10.24432/C5ZP40), D. Slate, UCI, 1991 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

These are sampled, scaled subsets of the original datasets. Dry Bean uses five of the seven classes. Satimage, Segment, MNIST and Letter use the [300/500 benchmarks](https://www.csie.ntu.edu.tw/~cjlin/papers/svmprob/data/) of [Ting-Fan Wu, Chih-Jen Lin and Ruby C. Weng (2004)](https://www.jmlr.org/papers/v5/wu04a.html). The files preserve the class labels, feature values and row order used in the experiments.

## Catalan embeddings and split indices

The [Catalan feature table](catalan_10speakers_crop0.75s.csv) has 2,000 rows in the original experiment order. Each row contains a numeric class label (`label`, 1–10) and 192 embedding values (`e1` through `e192`). Speaker identifiers, clip filenames and audio are excluded.

The [training](catalan_indices/train) and [test](catalan_indices/test) directories each contain 20 CSVs. For example, `catalan-0.csv` in each directory gives the ordered row numbers for split 0. Each CSV has one column, `row_index`. It counts from zero and excludes the header of the feature table. The indices refer to that table in its original order, **not** to the full Common Voice corpus or its metadata.

The study used 0.75-second clips from Common Voice Scripted Speech 27.0 (Catalan). The [preparation script](../../code/real_data/catalan_embeddings.py) uses a split seed of 2026. Each split includes 30 training examples and 50 test examples per class. No row index occurs in both subsets of the same split.

To reproduce the study's preprocessing, scale each feature column across all 2,000 rows using `-1 + 2 * (x - min(x)) / (max(x) - min(x))`. Keep the labels unchanged. Select rows in the listed order with pandas `table.iloc[indices["row_index"]]` or R `table[indices$row_index + 1L, ]`. The R experiment reads LIBSVM files named `train/catalan.scale-0` and `test/catalan.scale.t-0` for split 0, and similarly for splits 1–19.

The CSV preserves the original export precision of seven significant digits. The experiment scaled the embeddings before rounding them for CSV export, so the reconstructed values can differ slightly from the original split files.
