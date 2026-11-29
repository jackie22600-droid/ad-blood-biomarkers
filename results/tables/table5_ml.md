| Model                                                  | Contrast   | AUC           | 95% CI                |   Sensitivity |   Specificity |   Brier |
|:-------------------------------------------------------|:-----------|:--------------|:----------------------|--------------:|--------------:|--------:|
| 20-gene classifier (internal, honest nested selection) | AD_vs_CTL  | 0.828 ± 0.006 | 5 repeats             |               |               |         |
| 20-gene classifier (internal, apparent fixed panel)    | AD_vs_CTL  | 0.830         | optimistic comparator |               |               |         |
| frozen top-20 panel (external)                         | AD_vs_CTL  | 0.573         | 0.520-0.625           |         0.363 |         0.795 |   0.281 |
| frozen top-20 panel (external)                         | MCI_vs_CTL | 0.584         | 0.521-0.644           |         0.366 |         0.799 |   0.286 |
| signature score (external)                             | AD_vs_CTL  | 0.569         | 0.515-0.621           |         0.309 |         0.847 |         |
| signature score (external)                             | MCI_vs_CTL | 0.594         | 0.535-0.650           |         0.463 |         0.727 |         |
| age_sex (internal CV)                                  | AD_vs_CTL  | 0.534         |                       |         0.211 |         0.863 |   0.249 |
| age_sex (internal CV)                                  | MCI_vs_CTL | 0.526         |                       |         0.545 |         0.538 |   0.249 |
| APOE (internal CV)                                     | AD_vs_CTL  | 0.644         |                       |         0.561 |         0.76  |   0.223 |
| APOE (internal CV)                                     | MCI_vs_CTL | 0.538         |                       |         0.344 |         0.76  |   0.247 |
| APOE_age_sex (internal CV)                             | AD_vs_CTL  | 0.671         |                       |         0.596 |         0.752 |   0.224 |
| APOE_age_sex (internal CV)                             | MCI_vs_CTL | 0.563         |                       |         0.733 |         0.423 |   0.247 |
| panel20_APOE_age_sex (internal CV)                     | AD_vs_CTL  | 0.672         |                       |         0.596 |         0.711 |   0.232 |
| panel20_APOE_age_sex (internal CV)                     | MCI_vs_CTL | 0.602         |                       |         0.435 |         0.74  |   0.252 |