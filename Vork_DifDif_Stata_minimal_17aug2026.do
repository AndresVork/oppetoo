*******************************************************
* Juurdekasvude vahe (DiD) - minimalistlik Stata kood
* Vastab failile Vork_DifDif_ver3_lihtsustatud.Rmd
*******************************************************

clear all
set more off
set seed 12345

*------------------------------------------------------
* 0. Vajalikud lisapaketid: installeeri ainult puuduvad
*------------------------------------------------------
capture which moremata
if _rc ssc install moremata, replace

capture which kmatch
if _rc ssc install kmatch, replace

capture which ftools
if _rc ssc install ftools, replace

capture which reghdfe
if _rc ssc install reghdfe, replace

capture which avar
if _rc ssc install avar, replace

capture which eventstudyinteract
if _rc ssc install eventstudyinteract, replace

capture which drdid
if _rc ssc install drdid, replace

capture which csdid
if _rc ssc install csdid, replace

capture which require
if _rc ssc install require, replace


*------------------------------------------------------
* 1. Andmed ja rühmade võrdlus enne sobitamist
*------------------------------------------------------
*import delimited "adulttraining.csv", clear varnames(1)
import delimited "http://kodu.ut.ee/~avork/files/oppetoo/micro/adulttraining.csv", clear varnames(1)

tabstat palk2008 palk2009 dpalk0809 vanus, ///
    by(koolituses) stat(n mean sd)

foreach v in haridus mees eestlane seisund tootab2008 tootab2009 {
    tab `v' koolituses, col
}

tempfile wide
save `wide'
save wide

* Keskmine palk koolitus- ja kontrollrühmas
*import delimited "adulttraininglong.csv", clear varnames(1)
import delimited "http://kodu.ut.ee/~avork/files/oppetoo/micro/adulttraininglong.csv", clear varnames(1)

preserve
collapse (mean) palk, by(koolituses aasta)

twoway ///
    (connected palk aasta if koolituses==0) ///
    (connected palk aasta if koolituses==1), ///
    xtitle("Aasta") ytitle("Tuh. eurod") ///
    legend(order(1 "Kontroll" 2 "Koolituses"))
restore


*------------------------------------------------------
* 2. Sobitamine
*    R: MatchIt, Mahalanobis, 1:1, replacement, ATT
*------------------------------------------------------
use wide, clear

kmatch md koolituses ///
    haridus mees eestlane vanus palk2008 dpalk0809, ///
    ematch(seisund tootab2008 tootab2009) ///
    nn(1) att wgenerate(match_w)

* Tasakaal enne ja pärast sobitamist
kmatch summarize haridus mees eestlane vanus palk2008 palk2009 ///
    dpalk0809 seisund tootab2008 tootab2009

* Jäta alles sobitatud inimeste ID ja ATT kaal
keep if match_w > 0
keep id match_w

tempfile matchweights
save `matchweights'


*------------------------------------------------------
* 3. Sobitatud paneel
*------------------------------------------------------
*import delimited "adulttraininglong.csv", clear varnames(1)
import delimited "http://kodu.ut.ee/~avork/files/oppetoo/micro/adulttraininglong.csv", clear varnames(1)

merge m:1 id using `matchweights', keep(3) nogen

xtset id aasta

gen koolitatud = koolituses==1 & aasta>=koolitusaasta

* Lihtne meetme ajastuse kontroll (panelView ligikaudne vaste)
twoway ///
    (scatter id aasta if koolitatud==0, msymbol(square) msize(tiny)) ///
    (scatter id aasta if koolitatud==1, msymbol(square) msize(tiny)), ///
    xtitle("Aasta") ytitle("ID") ///
    legend(order(1 "Meetmeta" 2 "Pärast koolitust"))


*------------------------------------------------------
* 4. Mudel 1: konstantse mõjuga TWFE
*    R: feols(palk ~ koolitatud | id + aasta)
*------------------------------------------------------
reghdfe palk koolitatud [pw=match_w], ///
    absorb(id aasta) vce(cluster id)

estimates store TWFE


*------------------------------------------------------
* 5. Mudel 2: tavapärane dünaamiline TWFE
*    Võrdlusperiood = -1 ehk viimane aasta enne koolitust
*------------------------------------------------------
gen reltime = aasta-koolitusaasta if koolituses==1

gen pre3  = reltime==-3
gen pre2  = reltime==-2
* reltime==-1 jäetakse võrdlusperioodiks
gen post0 = reltime==0
gen post1 = reltime==1
gen post2 = reltime==2
gen post3 = reltime==3

foreach v in pre3 pre2 post0 post1 post2 post3 {
    replace `v' = 0 if koolituses==0
}

reghdfe palk pre3 pre2 post0 post1 post2 post3 [pw=match_w], ///
    absorb(id aasta) vce(cluster id)

estimates store TWFE_dynamic


*------------------------------------------------------
* 6. Mudel 3: Sun-Abraham
*    R: sunab(koolitusaasta, aasta, ref.p=-1)
*------------------------------------------------------
gen cohort_sa = koolitusaasta
replace cohort_sa = . if koolitusaasta==0

gen never_treated = koolitusaasta==0

eventstudyinteract palk pre3 pre2 post0 post1 post2 post3 ///
    [aw=match_w], ///
    cohort(cohort_sa) ///
    control_cohort(never_treated) ///
    absorb(id aasta) ///
    vce(cluster id)

* Märkus: eventstudyinteract annab Sun-Abrahami dünaamilised IW hinnangud.
* fixest::sunab(att=TRUE) täpset ühe käsu vastet siin ei ole.
* Üldise ATT saame allpool Callaway-Sant'Anna agregeerimisega.


*------------------------------------------------------
* 7. Callaway-Sant'Anna ATT(g,t)
*    R: att_gt(..., control_group="nevertreated", est_method="dr")
*------------------------------------------------------
csdid palk [iw=match_w], ///
    ivar(id) ///
    time(aasta) ///
    gvar(koolitusaasta) ///
    method(dripw) 

* Paralleelsete trendide pre-test
estat pretrend

* Üks keskmine ATT: R aggte(type="simple")
estat simple

* Dünaamiline/event-study ATT: R aggte(type="dynamic")
estat event
csdid_plot, ///
    xtitle("Aastad koolitusest") ///
    ytitle("Mõju palgale") ///
    title("Koolituse mõju palgale")

* Kalendriaja ATT: R aggte(type="calendar")
estat calendar

*******************************************************
* Lõpp
*******************************************************
