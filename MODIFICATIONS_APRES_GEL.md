# Changes made after the code freeze

The code was frozen on 24 November 2026 at 18:46 (`CODE_GELE.txt`, SHA-256 checksums of 40 files).
The three complete runs (24–26 November 2026) and the four ablations (26–27 November 2026; the last one ended on 27 November 2026 at 23:57) were run on the frozen code.

After the last run, four distributed files were changed. In two of them only a comment was edited and the code is identical. The other two are not executed by the benchmark (`benchmark/run_benchmark.py` → `main.analyser_patient`). None of these changes can affect the reported results.

| File | Changed on | SHA-256 at freeze | SHA-256 now |
|---|---|---|---|
| `outils/sauvegarder.py` | 28 Nov 2026, 01:13 | `9439a274b556d79cfcbf84ad2fb49bc918d19140c66d634bf4afd7c7d5488307` | `6ebf56d70125579f1693e2e0033fe5ef6d5d4e07cc56698e27138e04dfd1f2df` |
| `requirements.txt` | 28 Nov 2026, 12:16 | `613d609766d4f1a6cfd5ae4402a75ac0bda53d6bd26e364c33e35576746b1063` | `c753738b1fd336b94776ab2f3855c227d1eb1cc77dee7a622aa32b96b849a110` |
| `main.py` | 2 Dec 2026, 18:56 | `ba3c09446e455829d2123fefd0bd94e66f4efe2bbeacad9dc905cd9a9376cf4b` | `ed4ee845d0db3ef5d94366bde0f518976ec901e6055ee70e4bd41db5954e2062` |
| `benchmark/run_ablation.py` | 2 Dec 2026, 18:56 | `fa13091d293d7cf734ffd671c966fe6be9331943c70fd3b3ebd62a95995baa4e` | `a7d545bf319f4cec75f1470e47f4af4e79e596bcee8935bcd613643cb7f7a307` |

## `outils/sauvegarder.py`

This module writes only the audit file (JSON) and the PDF report of an analysis run through the command line or the web interface (`main.lancer_pipeline`). The benchmark does not import it.
The changes concern only the content and layout of these two outputs; in particular, when Exomiser retains no variant, the AI-MARRVEL fallback candidate list is now recorded under its own name (`liste_repli_aimarrvel_top5`) instead of under `exomiser_top5`.
The three example outputs in `examples/sorties/` were produced on 28 November 2026 (01:15–01:22) with this version.

## `requirements.txt`

The frozen file listed package versions that differed from those installed. It was regenerated with `pip freeze` in the environment used for all runs (Python 3.12.10, packages installed on 17 May 2026 and not updated since). It is read only at installation, never when the pipeline runs.

## `main.py` and `benchmark/run_ablation.py`

One comment line was shortened in each file (`main.py`, line 55; `benchmark/run_ablation.py`, line 2). No code was changed: Python's `ast` module gives the same syntax tree for the frozen and the current version of each file, so the code that runs is identical.

## Frozen files not distributed

`CODE_GELE.txt` lists every file frozen on 24 November 2026. The following files are frozen but not distributed in this repository, because neither the pipeline nor the reported analyses use them:

- local test scripts: `test_exo_hg38.py`, `test_lirical_hg38.py`, `test_paths.py`;
- empty modules: `outils/clinvar.py`, `outils/gnomad.py`;
- an unused module: `outils/comparaison.py`;
- preliminary analysis scripts from earlier benchmark versions: `benchmark/analyse_csv.py`, `benchmark/analyse_run2.py`, `benchmark/generate_vcfs.py`, `benchmark/identify_failed.py`, `benchmark/mehdi.py`, `benchmark/merge_run1.py`, `benchmark/stats_final.py`;
- `flask_agent/requirements.txt`;
- `verifier_versions.py`, a development check used before the freeze, also changed after the last run (28 November 2026, 01:01);
- `verifier_termes.py`, a development check used before the freeze.

## Checking the checksums

On a clone of this repository under Windows (the paths in `CODE_GELE.txt` use `\`), run `python figer_code.py --verifier`. Of the 40 frozen files, the 20 distributed and unchanged files match `CODE_GELE.txt`; the four files above are reported as modified, and their current checksums are those given in the table; the 16 files that are not distributed are reported as absent. The two scripts added after the freeze, `verifier_installation.py` (installation check) and `benchmark/mesurer_exomiser_brut.py` (Exomiser-only comparison), are reported as new.
