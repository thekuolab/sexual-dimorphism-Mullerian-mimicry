# sexual-dimorphism-Müllerian-mimicry
Codes and raw data accompanying the manuscript "Sexual difference in defense and the evolution of sexual dimorphism in Müllerian mimicry". Simulations datasets can be accessed at https://doi.org/10.5281/zenodo.24913305.

**Datasets:**

1. color_Z_pref_auto_2.csv: simulation data when the color locus is on the major sex chromosome and preference locus is on autosome, with heterogametic females

- **A_a11:** predator attack probability towards the homogametic sex with genotype C1C1 at equilibrium
- **A_a12:** predator attack probability towards the homogametic sex with genotype C1C2 at equilibrium
- **A_a22:** predator attack probability towards the homogametic sex with genotype C2C2 at equilibrium
- **A_a1:** predator attack probability towards the heterogametic sex with genotype C1 at equilibrium 
- **A_a2:** predator attack probability towards the heterogametic sex with genotype C2 at equilibrium
- **N_a11b11:** number of individuals with genotype C1C1P1P1 at equilibrium
- **N_a11b12:** number of individuals with genotype C1C1P1P2 at equilibrium
- **N_a11b22 - N_a2b22:** individuals with given genotypes at the C and P loci at equilibrium
- **p_a1:** frequency of C1 allele 
- **p_a2:** frequency of C2 allele 
- **p_b1:** frequency of P1 allele 
- **p_b2:** frequency of P2 allele 
- **lambdaL_homo:** asymptotic attack probability (level of defense) towards the homogametic sex
- **lambdaL_hete:** asymptotic attack probability (level of defense) towards the heterogametic sex
- **lambdaL_com1:** asymptotic attack probability (level of defense) towards the comimics that appear identical to individuals of the focal species that display the original warning pattern (comimic 1)
- **lambdaL_com2:** asymptotic attack probability (level of defense) towards the comimics that appear identical to individuals of the focal species that display the alternative warning pattern (comimic 2)
- **N_com1:** number of comimic 1 (equals 10000 in all simulations)
- **N_com2:** number of comimic 2 (equals 0 or 10000 depending on the scenario)
- **G:** similarity between the orignial and the alternative warning pattern (magnitude of cognitive generalization from predators)
- **msys:** mating system (lottery polygyny [lott] or polygamy [poly])
- **dominance:** whether mate preference is vision-based (P1 and P2 are codominant [co2]) or not (null)

2. color_Z_pref_auto_female_homo.csv: simulation data when the color locus is on the major sex chromosome and preference locus is on autosome, with homogametic females

- Column names and definitions are the same as in color_Z_pref_auto_2.csv

3. color_W_pref_auto.csv: simulation data when the color locus is on the minor sex chromosome and preference locus is on autosome, with heterogametic females

- **A_a11:** predator attack probability towards the homogametic sex at equilibrium 
- **A_c1:** predator attack probability towards the heterogametic sex with genotype C1 at equilibrium
- **A_c2:** predator attack probability towards the heterogametic sex with genotype C2 at equilibrium
- **N_a11b11:** number of the homogametic sex with genotype 1P1P1 at equilibrium
- **N_a11b12:** number of the homogametic sex with genotype P1P2 at equilibrium
- **N_a11b22:** number of the homogametic sex with genotypes P2P2 at equilibrium
- **N_c1b11:** number of the heterogametic sex with genotype C1P1P1 at equilibrium 
- **N_c1b12 - N_c2b22:** number of the heterogametic sex with given genotypes at the C and P loci at equilibrium 
- The rest of the column names and definitions are the same as in previous datasets

4. color_W_pref_auto_female_homo.csv: simulation data when the color locus is on the minor sex chromosome and preference locus is on autosome, with homogametic females

- Column names and definitions are the same as in color_W_pref_auto.csv

5. color_pref_Z.csv: simulation data when both the color and preference loci are on the major sex chromosome, with heterogametic females

- Column names and definitions are the same as in color_Z_pref_auto.csv 

6. color_pref_W.csv: simulation data when both the color and preference loci are on the minor sex chromosome, with heterogametic females

- Column names and definitions are the same as in color_W_pref_auto.csv

7. color_W_pref_auto_p0_2.csv: simulation data when the color locus is on the minor sex chromosome and preference locus is on autosome, with heterogametic females. The frequencies of the C1 and P1 alleles were to 0.6, 0.7, 0.8, 0.9, 0.99, and 0.999 at the start of separate simulationins.

- Column names and definitions are the same as in color_W_pref_auto.csv 

**R codes:**

1. analysis_color_Z_pref_auto_female_hete.R: codes for analyzing color_Z_pref_auto_2.csv
2. analysis_color_Z_pref_auto_female_homo.R: codes for analyzing color_Z_pref_auto_female_homo.csv
3. analysis_color_W_pref_auto_female_hete.R: codes for analyzing color_W_pref_auto_2.csv and color_W_pref_auto_p0_2.csv
4. analysis_color_W_pref_auto_female_homo.R: codes for analyzing color_W_pref_auto_female_homo.csv
5. analysis_color_pref_Z.R: codes for analyzing color_pref_Z.csv
6. analysis_color_pref_W.R: codes for analyzing color_pref_W.csv
