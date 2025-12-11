# sas-verlevnadsdata
data breast_canser;
    infile "/home/u64138575/sasuser.v94/breast_cancer.csv"
    dsd dlm=';' firstobs=2 truncover;
    length follow_up $30.;
    input age follow_up $;
    event = 1;
run;

proc lifetest data=breast_canser method=lt intervals=(30 to 90 by 10);
    time age;
run;

data breast_canser_censoring;
    infile "/home/u64138575/sasuser.v94/breast_cancer.csv"
    dsd dlm=';' firstobs=2 truncover;
    length follow_up $30.;
    input age follow_up $;
    if follow_up = "Diagnosis" then event = 1;
    else event = 0;
run;

proc lifetest data=breast_canser_censoring method=lt intervals=(30 to 90 by 10);
    time age*event(0);
run;

data petrochemical;
    infile "\filur01.it.liu.se\students\zerwa687\Downloads\petrochemical_survival_times.csv"
    dsd dlm=';' firstobs=2 truncover;
    input indivID age time status;
    event = (status = 2);
    if age = 55 then group = "Retire 55";
    else if age = 65 then group = "Retire 65";
run;

proc print data=petrochemical;
run;

ods output Quartiles = petro_q4
           Means    = petro_means;

proc lifetest data=petrochemical method=km
              plots=survival(cl cb);   /* cl = CI, cb = confidence band */
    time time*event(0);   /* 0 = censurerad, 1 = event */
    strata group;    /* jämför "Retire 55" vs "Retire 65" */
run;

ods output close;

proc print data=petro_q4; 
run;
proc print data=petro_means;    
run;

proc phreg data=petrochemical;
    class group (ref="Retire 65") / param=ref;
    model time*event(0) = group / rl;
run;

proc lifetest data=petrochemical plots=LS;
    time time*event(0);
    strata group;
run;

ods graphics on;
proc phreg data=petrochemical;
    class group (ref="Retire 65") / param=ref;
    model time*event(0) = group / rl;
    assess ph / resample;
run;
ods graphics off;

/* 导入数据 */
proc import out=heart
    datafile="/home/u64138575/sasuser.v94/heart.xls"
    dbms=xls replace;
    getnames=yes;
run;

proc print data=heart;
run;

/* 绘制生存曲线（含置信区间和置信带） */
ods graphics on;
proc lifetest data=heart plots=survival(cb=hw cl);
    time lenfol*fstat(0);
    strata chf;
run;
ods graphics off;

/* 初始 Cox 模型（含 age, gender, bmi, cvd） */
ods graphics on;
proc phreg data=heart;
    class gender(ref='0') cvd(ref='0') / param=ref;
    model lenfol*fstat(0) = age gender bmi cvd / rl;
run;
ods graphics off;

/* 逐步回归模型选择（最终模型） */
ods graphics on;
proc phreg data=heart;
    class gender(ref='0')
          cvd(ref='0')
          afb(ref='0')
          sho(ref='0')
          chf(ref='0')
          av3(ref='0')
          miord(ref='0')
          mitype(ref='0')
          year(ref='1') / param=ref;
    model lenfol*fstat(0) = 
          age gender bmi cvd
          hr sysbp diasbp
          afb sho chf av3
          miord mitype year
          / selection=stepwise
            slentry=0.15
            slstay=0.10
            details
            rl;
run;
ods graphics off;

