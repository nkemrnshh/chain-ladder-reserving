# Claims reserving on a run-off triangle in R

Chain-ladder, Mack standard errors, a bootstrap and Bornhuetter-Ferguson on one general insurance claims triangle, with a back-test on a locked diagonal. Written in R, using the `ChainLadder` package.

The data is the `GenIns` triangle that ships with the package (10 origin years by 10 development years, cumulative claims). See `?GenIns` in R for its source. The data is not copied into this repository: the scripts load it from the package. I did not use a real insurer's data, and nothing here describes any particular company.

I built it to practise the reserving workflow end to end: estimate the outstanding claims, say how uncertain the estimate is, and test whether the method would have worked.

![Total reserve under each method and assumption](output/07_reserve_ladder.png)

## What I did

| Script | What it does |
|---|---|
| `01_inspect_data.R` | Lists the datasets in the package and checks which have premiums (none do) |
| `02_development_factors.R` | Locks the latest diagonal, then age-to-age factors, calendar-year check and an exploratory tail fit on the 9 x 9 training triangle |
| `03_chain_ladder_mack.R` | Chain-ladder reserve and Mack standard errors on the full triangle, with sensitivity to the averaging method and the tail |
| `04_bootstrap.R` | Bootstrap distribution of the total reserve (10,000 simulations, over-dispersed Poisson and gamma) |
| `05_bornhuetter_ferguson.R` | Bornhuetter-Ferguson and Cape Cod, with sensitivity to the a priori ultimate |
| `06_backtest.R` | Opens the locked diagonal and compares actual with expected claims for each method |
| `07_final_comparison.R` | Puts every estimate on one ladder and states the selected estimate and its range |

## Results

Amounts are in the units of the package data.

- **Selected estimate:** chain-ladder with volume-weighted factors and a tail of 1.00, total reserve **18,680,856**. I fixed this choice before running the back-test. Origin years 8 to 10 make up 69% of it, because they are the least developed.
- **Mack standard error:** about 2.44 million (13% of the reserve).
- **Bootstrap:** mean 18.85 million, standard deviation 2.96 million (16%). The 5th to 95th percentile runs from 14.3 to 23.9 million, and the 99.5th percentile is 27.7 million. The over-dispersed Poisson and gamma versions give almost the same answer.
- **Bornhuetter-Ferguson** gives 16.86 million with my base prior, and Cape Cod gives 17.47 million. The biggest difference from chain-ladder is origin year 8 (2.89 million against 3.92 million), where chain-ladder rests on unusually high early factors.
- **The assumptions move the answer more than the model's own uncertainty does.** A tail of 1.05 adds 14% to the reserve and a tail of 1.10 adds 28%. Using only the latest diagonal adds 17%. Each 0.5 million change in the BF prior moves the total by about 1.7 million.
- **Back-test:** fitted on the training triangle, all three methods expected fewer claims than emerged in the latest year. Actual divided by expected was 1.17 for chain-ladder, 1.24 for Bornhuetter-Ferguson and 1.25 for Cape Cod. Chain-ladder had the lowest error, but this is one diagonal, so I did not switch methods because of it. For the newest origin year, Bornhuetter-Ferguson expected 362 thousand in the first development year and 344 thousand emerged.

## Limitations

- The triangle is small. The late development factors rest on one to three observations, and the reserve for the three newest origin years depends heavily on the early factors.
- `GenIns` has no premiums or other exposure measure, so the usual "premium times expected loss ratio" prior for Bornhuetter-Ferguson is not available. I set the a priori ultimate by a rule: the average chain-ladder ultimate of the four oldest origin years, the same for every origin year. That uses the triangle's own data and treats volume as roughly constant, so it is not an independent prior.
- The tail factor is an assumption the triangle cannot test. The base case of 1.00 is the usual treatment for this triangle. An exploratory fit suggested about 1.10 but rests on six noisy points.
- The Mack standard errors and the bootstrap cover process and parameter risk under the model. They do not include the tail, model error or a calendar-year effect, so the true uncertainty is wider than either shows.
- The back-test uses one diagonal and nine origin years, so it has little power. The lock was also only procedural: the full triangle was printed before the diagonal was set aside, and `GenIns` is a well-known benchmark.
- In the back-test the tail of 1.00 predicts no further claims for the oldest origin year, but some emerged, which is a further sign that the tail is not exactly 1.00.
- I did not model calendar-year effects, inflation or changes in claims handling. The step 2 check on the training triangle found no clear pattern, but the latest diagonal came in above expectation for most origin years.

## How to run

You need R 4.x. I used R 4.6.2 and `ChainLadder` 0.2.21. The scripts install the package if it is missing.

In R or RStudio, set the working directory to the project folder, then run the scripts in order:

```r
setwd("path/to/your/project/folder")
source("scripts/01_inspect_data.R")
source("scripts/02_development_factors.R")
source("scripts/03_chain_ladder_mack.R")
source("scripts/04_bootstrap.R")
source("scripts/05_bornhuetter_ferguson.R")
source("scripts/06_backtest.R")
source("scripts/07_final_comparison.R")
```

Each script writes a log, tables and charts to an `output/` folder. Step 4 uses a fixed random seed (2026), so it gives the same bootstrap results each time. Step 2 saves the latest diagonal in a file marked `LOCKED`, and only step 6 opens it.

## Files

```
scripts/     the seven R scripts
output/      logs, CSV tables and PNG charts from each step
README.md
Reserving_Writeup.pdf   short write-up of method, results and limitations
```
