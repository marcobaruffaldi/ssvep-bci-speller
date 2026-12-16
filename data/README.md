# External EEG input

Place the corresponding OpenBMI SSVEP MAT file in this directory. The default path selected in `elena_def.m` is:

```text
data/sess02_subj16_EEG_SSVEP.mat
```

No participant data or derived feature files are distributed in this repository. Obtain the input independently under the applicable dataset terms. Change `matfile` near the top of the main script to select another subject/session.

The script reads a MATLAB structure named `EEG_SSVEP_test`, with:

| Field | Expected content |
|---|---|
| `fs` | Sampling frequency in Hz |
| `chan` | Channel names, including O1, Oz and O2 |
| `smt` | Trial EEG ordered as samples × trials × channels |
| `y_dec` | Optional nonempty vector of numeric class labels |
| `y_logic` | Class × trial one-hot labels, used if `y_dec` is absent/empty |
| `pre_rest` | Optional resting EEG before the task, samples × channels |
| `post_rest` | Optional resting EEG after the task, samples × channels |

The selected acquisition uses four stimulation classes at 12, 8.57, 6.67 and 5.45 Hz. The class labels must correspond to this ordering. The original implementation uses O1/Oz/O2, 4 s of stimulation per trial, and pre/post rest when available.

The `.gitignore` excludes MAT files and common EEG recording formats to keep datasets local.
