* Encoding: UTF-8.
* 01_data_preparation.sps: SPSS syntax that prepared the frozen analysis data file from the raw SoSci Survey export (comments in German).
* Variables were renamed from the SoSci item codes before this syntax was run; the age and free-text checks were done by hand.

***Auswertung Trauma-Survey***
 
***Flow Chart: Überprüfung Einschlusskriterien
 
COMPUTE Einschluss = 3.
IF (A101 = 1 AND A102 = 1 AND A103 = 1) Einschluss = 1.
IF (A101 = 2 OR A102 = 2 OR A103 = 2) Einschluss = 0.
VARIABLE LABELS Einschluss "Einschlussvariable".
VALUE LABELS Einschluss 0 "Ausschluss" 1 "Einschluss" 3 "Fehler".
EXECUTE.

 
***Bereinigung Datensatz
    Löschen: Serial, REF QUESTNR, MODE
    
***Umbenennen der Variablen: Siehe Syntax Recode
    
***Age: alle Textteile l�schen, erst dann String to numeric (Felder mti Textteilen werden gel�scht) 
    auf Plausibilität prüfen (min/max) - 2 Altersangaben (1,120) erausgenommen, siehe Protokoll
    
***Language: String to numeric

Compute langu = $sysmis. 
IF (LANGUAGE = 'eng' ) langu = 1. 
IF (LANGUAGE = 'ger') langu = 0. 
Variable labels langu 'language numeric'.
Value Labels langu
0 'German'
1 'English'.
Execute.

***missings
    
compute ceq_miss = nmiss(ceq_01,
ceq_02,
ceq_03,
ceq_04,
ceq_05,
ceq_06,
ceq_07,
ceq_08,
ceq_09,
ceq_10,
ceq_11,
ceq_12,
ceq_13,
ceq_14,
ceq_15,
ceq_16,
ceq_17,
ceq_18,
ceq_19,
ceq_20,
ceq_21,
ceq_22,
ceq_23,
ceq_24,
ceq_25,
ceq_26).
Variable labels ceq_miss 'ceq_missings'.
execute.

compute apeq_miss = nmiss(apeq_01,
apeq_02,
apeq_03,
apeq_04,
apeq_05,
apeq_06,
apeq_07,
apeq_08,
apeq_09,
apeq_10,
apeq_11,
apeq_12,
apeq_13,
apeq_14,
apeq_15,
apeq_16,
apeq_17,
apeq_18,
apeq_19,
apeq_20,
apeq_21,
apeq_22,
apeq_23,
apeq_24,
apeq_25,
apeq_26,
apeq_27,
apeq_28,
apeq_29,
apeq_30,
apeq_31,
apeq_32).
Variable labels apeq_miss 'apeq_missings'.
execute.

compute pcl_miss = nmiss(pcl_01,
pcl_02,
pcl_03,
pcl_04,
pcl_05,
pcl_06,
pcl_07,
pcl_08,
pcl_09,
pcl_10,
pcl_11,
pcl_12,
pcl_13,
pcl_14,
pcl_15,
pcl_16,
pcl_17,
pcl_18,
pcl_19,
pcl_20).
Variable labels pcl_miss 'pcl_missings'.

compute ptgi_miss = nmiss(ptgi_01,
ptgi_02,
ptgi_03,
ptgi_04,
ptgi_05,
ptgi_06,
ptgi_07,
ptgi_08,
ptgi_09,
ptgi_10,
ptgi_11,
ptgi_12,
ptgi_13,
ptgi_14,
ptgi_15,
ptgi_16,
ptgi_17,
ptgi_18,
ptgi_19,
ptgi_20,
ptgi_21).
Variable labels ptgi_miss 'ptgi_missings'.
execute.



***Mittelwerte/Summenwerte
    
*CEQ: 0 bis 5
1.transform all item-level data into “percentage of maximum possible”
a. make sure responses are on a 0-origin scale (if your response data have a range of 1–6, subtract “1” from each response)
b.divide each response by the maximum response (if your response data are on a 0-origin scale, divide by 5)
2.Compute the average of all transformed item scores for the items in each subscale to get that subscale score
3.Compute the average all transformed item scores across all items to get the CEQ total score
    
*1a: umkodieren in andere variable - nur andere Möglichekeit
    
*RECODE ceq_01 (1=0) (2=1) (3=2) (4=3) (5=4) (6=5) INTO ceq_01r.
*VARIABLE LABELS  ceq_01r 'ceq_01 umkodiert'.
*EXECUTE.
    
*umkodieren in selbe varibale

RECODE ceq_01 ceq_02 ceq_03 ceq_04 ceq_05 ceq_06 ceq_07 ceq_08 ceq_09 ceq_10 ceq_11 ceq_12 ceq_13 
    ceq_14 ceq_15 ceq_16 ceq_17 ceq_18 ceq_19 ceq_20 ceq_21 ceq_22 ceq_23 ceq_24 ceq_25 ceq_26 (1=0) 
    (2=1) (3=2) (4=3) (5=4) (6=5).
EXECUTE.

*Wertelabels umbenennen

*1b: 

DO REPEAT oldVar = ceq_01 ceq_02 ceq_03 ceq_04 ceq_05 ceq_06 ceq_07 ceq_08 ceq_09 ceq_10
                 ceq_11 ceq_12 ceq_13 ceq_14 ceq_15 ceq_16 ceq_17 ceq_18 ceq_19 ceq_20
                 ceq_21 ceq_22 ceq_23 ceq_24 ceq_25 ceq_26
  / newVar = ceq_d_01 ceq_d_02 ceq_d_03 ceq_d_04 ceq_d_05 ceq_d_06 ceq_d_07 ceq_d_08 ceq_d_09 ceq_d_10
                 ceq_d_11 ceq_d_12 ceq_d_13 ceq_d_14 ceq_d_15 ceq_d_16 ceq_d_17 ceq_d_18 ceq_d_19 ceq_d_20
                 ceq_d_21 ceq_d_22 ceq_d_23 ceq_d_24 ceq_d_25 ceq_d_26.
    COMPUTE newVar = oldVar / 5.
END REPEAT.
EXECUTE.


*3. mean

COMPUTE ceq_mean = MEAN(ceq_d_01, ceq_d_02, ceq_d_03, ceq_d_04, ceq_d_05, ceq_d_06, ceq_d_07, ceq_d_08, ceq_d_09, ceq_d_10,
                 ceq_d_11, ceq_d_12, ceq_d_13, ceq_d_14, ceq_d_15, ceq_d_16, ceq_d_17, ceq_d_18, ceq_d_19, ceq_d_20,
                 ceq_d_21, ceq_d_22, ceq_d_23, ceq_d_24, ceq_d_25, ceq_d_26).
Variable Labels ceq_mean 'mean CEQ'.
EXECUTE.

*APEQ: 0-100
    
DO REPEAT var = apeq_01 apeq_02 apeq_03 apeq_04 apeq_05 apeq_06 apeq_07 apeq_08 apeq_09 apeq_10
                 apeq_11 apeq_12 apeq_13 apeq_14 apeq_15 apeq_16 apeq_17 apeq_18 apeq_19 apeq_20
                 apeq_21 apeq_22 apeq_23 apeq_24 apeq_25 apeq_26 apeq_27 apeq_28 apeq_29 apeq_30
                 apeq_31 apeq_32.
    COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

*Wertelabels umbenennen
    
*Mittelwerte berechnen

COMPUTE apeq_ACE_mean =MEAN(apeq_07, apeq_13, apeq_18, apeq_32, apeq_03, apeq_09, apeq_22, apeq_27, apeq_04, apeq_11, apeq_20, apeq_30).
Variable Labels apeq_ACE_mean 'mean APEQ acceptance-rel exp'.
EXECUTE.

COMPUTE apeq_AVE_mean =MEAN(apeq_05, apeq_15, apeq_24, apeq_28, apeq_08, apeq_14, apeq_23, apeq_31, apeq_06, apeq_16, apeq_19, apeq_29).
Variable Labels apeq_AVE_mean 'mean APEQ avoidance-rel exp'.
EXECUTE.

COMPUTE apeq_Intro_mean =MEAN(apeq_02, apeq_12, apeq_17, apeq_25).
Variable Labels apeq_Intro_mean 'mean APEQ Introspection'.
EXECUTE.

COMPUTE apeq_inter_mean =MEAN(apeq_01, apeq_10, apeq_21, apeq_26).
Variable Labels apeq_inter_mean 'mean APEQ Interaction'.
EXECUTE.

*PCL: 0-4
The PCL-5 can determine a provisional diagnosis in two ways:
• Summing all 20 items (range 0-80) and using a cut-point score of 31-33 appears to be reasonable based
upon current psychometric work. However, when choosing a cutoff score, it is essential to consider the goals
of the assessment and the population being assessed. The lower the cutoff score, the more lenient the
criteria for inclusion, increasing the possible number of false-positives. The higher the cutoff score, the more
stringent the inclusion criteria and the more potential for false-negatives.
* Treating each item rated as 2 = “Moderately” or higher as a symptom endorsed, then following the DSM-5
diagnostic rule which requires at least: 1 Criterion B item (questions 1-5), 1 Criterion C item (questions 6-7),
2 Criterion D items (questions 8-14), 2 Criterion E items (questions 15-20). In general, use of a cutoff score
tends to produce more reliable results than the DSM-5 diagnostic rule.
    
DO REPEAT var = pcl_01
pcl_02
pcl_03
pcl_04
pcl_05
pcl_06
pcl_07
pcl_08
pcl_09
pcl_10
pcl_11
pcl_12
pcl_13
pcl_14
pcl_15
pcl_16
pcl_17
pcl_18
pcl_19
pcl_20.
    COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

*Wertelabels umbenennen

COMPUTE pcl_sum =SUM(pcl_01,
pcl_02,
pcl_03,
pcl_04,
pcl_05,
pcl_06,
pcl_07,
pcl_08,
pcl_09,
pcl_10,
pcl_11,
pcl_12,
pcl_13,
pcl_14,
pcl_15,
pcl_16,
pcl_17,
pcl_18,
pcl_19,
pcl_20).
Variable Labels pcl_sum 'Sum PCL-5'.
EXECUTE.


COMPUTE pcl_intru_sum =SUM(pcl_01,
pcl_02,
pcl_03,
pcl_04,
pcl_05).
Variable Labels pcl_intru_sum 'Sum PCL-5 B: intrusion'.
EXECUTE.


COMPUTE pcl_avoid_sum =SUM(
pcl_06,
pcl_07).
Variable Labels pcl_avoid_sum 'Sum PCL-5 C: avoidance'.
EXECUTE.


COMPUTE pcl_mood_sum =SUM(
pcl_08,
pcl_09,
pcl_10,
pcl_11,
pcl_12,
pcl_13,
pcl_14).
Variable Labels pcl_mood_sum 'Sum PCL-5 D: mood and cognitions'.
EXECUTE.


COMPUTE pcl_arousal_sum =SUM(
pcl_15,
pcl_16,
pcl_17,
pcl_18,
pcl_19,
pcl_20).
Variable Labels pcl_arousal_sum 'Sum PCL-5 E: arousal'.
EXECUTE.

*PTGI

DO REPEAT var = ptgi_01
ptgi_02
ptgi_03
ptgi_04
ptgi_05
ptgi_06
ptgi_07
ptgi_08
ptgi_09
ptgi_10
ptgi_11
ptgi_12
ptgi_13
ptgi_14
ptgi_15
ptgi_16
ptgi_17
ptgi_18
ptgi_19
ptgi_20
ptgi_21.
    COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

*Wertelabels umbenennen

COMPUTE ptgi_sum =SUM(ptgi_01,
ptgi_02,
ptgi_03,
ptgi_04,
ptgi_05,
ptgi_06,
ptgi_07,
ptgi_08,
ptgi_09,
ptgi_10,
ptgi_11,
ptgi_12,
ptgi_13,
ptgi_14,
ptgi_15,
ptgi_16,
ptgi_17,
ptgi_18,
ptgi_19,
ptgi_20,
ptgi_21).
Variable Labels ptgi_sum 'Sum PTGI'.
EXECUTE.

COMPUTE ptgi_strength_sum =SUM(
ptgi_04,
ptgi_10,
ptgi_12,
ptgi_19).
Variable Labels ptgi_strength_sum 'Sum PTGI Strength'.
EXECUTE.

COMPUTE ptgi_poss_sum =SUM(ptgi_03,
ptgi_07,
ptgi_11,
ptgi_14,
ptgi_17).
Variable Labels ptgi_poss_sum 'Sum PTGI Possibilities'.
EXECUTE.

COMPUTE ptgi_rel_sum =SUM(ptgi_06,
ptgi_08,
ptgi_09,
ptgi_15,
ptgi_16,
ptgi_20,
ptgi_21).
Variable Labels ptgi_rel_sum 'Sum PTGI Relationships'.
EXECUTE.

COMPUTE ptgi_growth_sum =SUM(ptgi_05,
ptgi_18).
Variable Labels ptgi_growth_sum 'Sum PTGI Spiritual Growth'.
EXECUTE.

COMPUTE ptgi_app_sum =SUM(ptgi_01,
ptgi_02,
ptgi_13).
Variable Labels ptgi_app_sum 'Sum PTGI Appreciation Life'.
EXECUTE.


***Substanzen
    
COMPUTE subs_psy_count = SUM(
  (subs_LSD = 2) + (subs_Psilo = 2) + (subs_DMT = 2) + (subs_Aya = 2) +
    (subs_Mesc = 2) + (subs_5MeO = 2) + (subs_DOM = 2) + (subs_DOI = 2) + (subs_MDMA = 2) +
    (subs_2CB = 2) + (subs_Keta = 2) + (subs_Cannabis = 2) + (subs_Other = 2) + (subs_na = 2)
).
EXECUTE.

COMPUTE subs_others_count = SUM((other_subs_alc = 2) + 
(other_subs_amph = 2) +
(other_subs_cocaine = 2) +
(other_subsr_opiate = 2) +
(other_subs_benzo = 2) +
(other_subs_disso = 2) +
(other_subs_inhal = 2) +
(other_subs_other = 2) 
).
EXECUTE.


Compute Subs_count_all = Sum((subs_psy_count) + (subs_others_count)). 
    Execute.

IF (subs_psy_count = 1) subs_psy_mix = 1.
IF (subs_psy_count > 1) subs_psy_mix = 2.
EXECUTE.

IF (subs_count_all = 1) subs_mix_all = 1.
IF (subs_count_all > 1) subs_mix_all = 2.
EXECUTE.



***Setting 
    *umkodieren 2-->0, 1 bleibt 1
    
RECODE setting_quiet_nature (2=0).
RECODE setting_quiet_inside (2=0).
RECODE setting_therapeutics (2=0).
RECODE setting_party (2=0).
RECODE setting_retreat (2=0).
RECODE setting_ceremony (2=0).
RECODE setting_research (2=0).
RECODE setting_tripsitter (2=0).
RECODE setting_tripsitter_drug (2=0).
EXECUTE.

*per hand labels ändern

***Set: Auf 0 bis 3 rekodieren
    
DO REPEAT var =  
set_psych
set_somatic
set_confront_feelings
set_escape_feelings
set_wellbeing
set_performance
set_friends
set_curiosity
set_distraction
set_boredom
set_grwoth
set_intox
set_fun
set_spiritual
set_party
set_selfaware
set_peer
set_religion
set_creativity
set_nature
set_relaxation
set_sex.
COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

*Labels auf 0-3 händisch umkodieren

***VAS 0-100 umkodieren
  
*memory certainty
 
 DO REPEAT var =  
memory_certainty.
COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

 *Suffering acute umkodiere
    
DO REPEAT var =  
ptsd_suffering_acute.
COMPUTE var = var - 1.
END REPEAT.
EXECUTE.


***HPPD
    
DO REPEAT var =  hppd_peripher
hppd_color_flashes
hppd_intense_colors
hppd_lines
hppd_afterimage
hppd_halo
hppd_micro
hppd_macro.
    COMPUTE var = var - 1.
END REPEAT.
EXECUTE.

*Wertelabels umbenennen
    

*HPPD Gruppierungen
    
*1. Erstmal müssen die Freitxte umkodiert werden, ob darin ein valides visuelles Symptom geschildert wird --> in hppd_other 1=Ja 0=nein
    
**Erstellen der Gruppenvariable "group_hppd_any".
COMPUTE group_hppd_any = (MAX(hppd_peripher, hppd_color_flashes, hppd_intense_colors, hppd_lines, hppd_afterimage, hppd_halo, hppd_micro, hppd_macro, hppd_other) >= 1).

* Labels und Ausführung.
VARIABLE LABELS group_hppd_any '1 = HPPD in irgendeiner Variable >= 1, 0 = Nein'.
VALUE LABELS group_hppd_any 0 'Nein' 1 'Mindestens eine Variable >= 1'.
EXECUTE.
    

* Erstellen der Gruppenvariable "group_hppd_full".
COMPUTE group_hppd_full = (group_hppd_any = 1 AND hppd_suffering = 2 AND (hppd_disease = 3 OR hppd_disease = 4)).

* Labels und Ausführung.
VARIABLE LABELS group_hppd_full '1 = group_hppd_any = 1, hppd_suffering = 2 und hppd_disease = 3 oder 4, 0 = Eine oder mehrere Bedingungen nicht erfüllt'.
VALUE LABELS group_hppd_full 0 'Bedingungen nicht erfüllt' 1 'Alle Bedingungen erfüllt'.
EXECUTE.


* Erstellen der Gruppenvariable "group_hppd_strong".
COMPUTE group_hppd_strong = (MAX(hppd_peripher, hppd_color_flashes, hppd_intense_colors, hppd_lines, hppd_afterimage, hppd_halo, hppd_micro, hppd_macro, hppd_other) >= 2 AND 
                          hppd_suffering = 2 AND 
                          (hppd_disease = 3 OR hppd_disease = 4)).

* Labels und Ausführung.
VARIABLE LABELS group_hppd_strong '1 = Mindestens eine HPPD Variable => 2, hppd_suffering = 2 und hppd_disease = 3 oder 4, 0 = Eine oder mehrere Bedingungen nicht erfüllt'.
VALUE LABELS group_hppd_strong 0 'Bedingungen nicht erfüllt' 1 'Alle Bedingungen erfüllt'.
EXECUTE.

* Erstellen der Gruppenvariable "group_hppd_constant".
COMPUTE group_hppd_constant = (MAX(hppd_peripher, hppd_color_flashes, hppd_intense_colors, hppd_lines, hppd_afterimage, hppd_halo, hppd_micro, hppd_macro, hppd_other) = 3 AND 
                          hppd_suffering = 2 AND 
                          (hppd_disease = 3 OR hppd_disease = 4)).

* Labels und Ausführung.
VARIABLE LABELS group_hppd_constant '1 = Mindestens eine HPPD Variable = 3, hppd_suffering = 2 und hppd_disease = 3 oder 4, 0 = Eine oder mehrere Bedingungen nicht erfüllt'.
VALUE LABELS group_hppd_constant 0 'Bedingungen nicht erfüllt' 1 'Alle Bedingungen erfüllt'.
EXECUTE.




****PTSD Gruppierungen
***At least one symptom (PCL-5)
    
COMPUTE group_PCL_any = (pcl_sum > 0).
VARIABLE LABELS group_PCL_any '1 = PCL > 0, 0 = PCL = 0'.
VALUE LABELS group_PCL_any 0 'PCL = 0' 1 'PCL > 0'.
EXECUTE.

***PCL-5 Cut-off von 33

COMPUTE group_PCL_cut = (pcl_sum > 32).
VARIABLE LABELS group_PCL_cut '1 = PCL > 32, 0 = PCL <= 32'.
VALUE LABELS group_PCL_cut 0 'PCL <= 32' 1 'PCL > 32'.
EXECUTE.

***ein Symptom aus jedem Cluster

*Prüfen, ob in den Variablen pcl_01 bis pcl_05 mindestens ein Wert > 0 ist.
COMPUTE group1 = (MAX(pcl_01 TO pcl_05) > 0).

* Prüfen, ob in den Variablen pcl_06 bis pcl_07 mindestens ein Wert > 0 ist.
COMPUTE group2 = (MAX(pcl_06 TO pcl_07) > 0).

* Prüfen, ob in den Variablen pcl_08 bis pcl_14 mindestens ein Wert > 0 ist.
COMPUTE group3 = (MAX(pcl_08 TO pcl_14) > 0).

* Prüfen, ob in den Variablen pcl_15 bis pcl_20 mindestens ein Wert > 0 ist.
COMPUTE group4 = (MAX(pcl_15 TO pcl_20) > 0).

* Erstellen der finalen Gruppenvariable, die 1 ist, wenn in allen Gruppen mindestens ein Wert > 0 ist.
COMPUTE group_PCL_every_cat = (group1 = 1 AND group2 = 1 AND group3 = 1 AND group4 = 1).

* Labels und Ausführung.
VARIABLE LABELS group_PCL_every_cat '1 = Jeder Kategorie PCL > 0, 0 = Eine oder mehrere Kategorien PCL = 0'.
VALUE LABELS group_PCL_every_cat 0 'Eine oder mehrere Kategorien PCL = 0' 1 'Jede Kategorie PCL > 0'.
EXECUTE.

***ein Symptom aus jedem Cluster und Cut-Off erfüllt
  
* Erstellen der Gruppenvariable "group_PCL_cut_cat".
COMPUTE group_PCL_cut_cat = (group_PCL_cut = 1 AND group_PCL_every_cat = 1).

* Labels und Ausführung.
VARIABLE LABELS group_PCL_cut_cat '1 = Beide Gruppenvariablen PCL_cut und PCL_every_cat sind 1, 0 = Eine oder beide sind 0'.
VALUE LABELS group_PCL_cut_cat 0 'Eine oder beide = 0' 1 'Beide = 1'.
EXECUTE.

***ein Symptom aus jedem Cluster und Cut-Off erfüllt + Zeitkriterium
    
* Erstellen der Gruppenvariable "group_PCL_cut_cat_time".
COMPUTE group_PCL_cut_cat_time = (group_PCL_cut_cat = 1 AND ptsd_duration >4).

* Labels und Ausführung.
VARIABLE LABELS group_PCL_cut_cat_time '1 = PCL_cut_cat = 1 und PTSD Dauer > 4, 0 = Eine oder beide Bedingungen nicht erfüllt'.
VALUE LABELS group_PCL_cut_cat_time 0 'Bedingungen nicht erfüllt' 1 'Beide Bedingungen erfüllt'.
EXECUTE.

***ein Symptom aus jedem Cluster und Cut-Off erfüllt + Zeitkriterium + Suffering

* Erstellen der Gruppenvariable "group_PTSD_full".
COMPUTE group_PTSD_full = (group_PCL_cut_cat_time = 1 AND ptsd_suffering_general = 1).

* Labels und Ausführung.
VARIABLE LABELS group_PTSD_full '1 = PCL_cut_cat_time = 1 und allgemeines Leiden durch PTSD = 1, 0 = Eine oder beide Bedingungen nicht erfüllt'.
VALUE LABELS group_PTSD_full 0 'Bedingungen nicht erfüllt' 1 'Beide Bedingungen erfüllt'.
EXECUTE.


***CASMIN
    
RECODE edu (1=1) (2=1) (3=1) (4=2) (5=2) (6=2) (7=3) (8=3) (9=3) INTO edu_casmin.
VARIABLE LABELS  edu_casmin 'edu_casmin'.



* Erstellt eine neue Variable trauma_group_single basierend auf trauma_group_final, 
* oder setzt sie auf Basis der Einzelgruppen, wenn trauma_group_final missing ist.

COMPUTE trauma_group_single = trauma_group_final.

IF (MISSING(trauma_group_final) AND trauma_group_exp = 2) trauma_group_single = 1.
IF (MISSING(trauma_group_final) AND trauma_group_mem = 2) trauma_group_single = 2.
IF (MISSING(trauma_group_final) AND trauma_group_trauma = 2) trauma_group_single = 3.
IF (MISSING(trauma_group_final) AND trauma_group_none = 2) trauma_group_single = 4.
Execute.




***Interaktion
   
COMPUTE xy_AVE_ACE = apeq_AVE_mean *apeq_ACE_mean.
    Execute.

DESCRIPTIVES VAR=apeq_ACE_mean apeq_AVE_mean
/SAVE.

DESCRIPTIVES VAR=xy_AVE_ACE
/SAVE.

DESCRIPTIVES VAR=pcl_sum ptgi_sum
/SAVE.

COMPUTE Zxy_ZAVE_ZACE = Zapeq_AVE_mean *Zapeq_ACE_mean.
    Execute.
