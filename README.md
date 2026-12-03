# bonobo-visual-affordance

Research compendium for Liu, C., Epping, A. J., Taglialatela, J., Hopkins, W. D., & Stout, D. "Learning to discriminate between stone flakes and nodules bonobos (Pan paniscus): Implications for the origin of lithic technology"





\## File Structure



The repository is organized into three main directories: analysis, data, and output.





\### script



\* `Script.R` ... This is the R script generating the main results and figures of this paper.





\### data



\* `core\_vs\_flake\_training.csv`... This dataset contains the results of the core-versus-flake discrimination training experiment. Each bonobo participated in multiple sessions, with each session consisting of up to 10 trials.

The dataset contains four variables:

- **Individual**: The name of the bonobo participating in the experiment.

- **Session**: The identification number of the experimental session. Each session consists of 10 trials.

- **Trial**: The identification number of each trial within a session, ranging from 1 to a maximum of 10.

- **Results**: The bonobo's choice in each trial. Three possible values are recorded:
  - `c`: The bonobo selected the core.
  - `f`: The bonobo selected the flake.
  - `na`: The bonobo made no choice in that trial.



\* `flake data.csv`... This csv file documents the metrics of flakes used in the experiment.



\* `nodule data.csv`... This csv file combines the metrics of nodules used in the experiment.







\### output







\* `Fig.1.bonobo\_kinship\_pedigree.png` ... This is Fig.1 in the manuscript.



\* `Fig.2.png` ... This is Fig.2 in the manuscript.



\* `Fig.3.png` ... This is Fig.3 in the manuscript.



\* `Table\_1\_metrics.csv` ... This is Table 1 in the manuscript.



\* `Table\_2\_individual\_learning\_models.csv` ... This is Table 2 in the manuscript.







\## Help



Please contact raylc1996@outlook.com if you have any questions related to the code or data.













