dm 'odsresults; clear;';
dm "log; clear; ";


/* ============ 1. Import the data ================================== */
libname data "C:\Users\41142276\Desktop";

proc iml;

Rdim      = 11;
K         = 3;
lambda    = 0.1;
maxiter   = 500;   /* as in the paper; use 20 for a quick test   */
GC_SKIP1  = 1;     /* 1 = leave out j=1 (P_{i,>=1}=1 always)      */
DO_TABLE3 = 1;
DO_SELECT = 0;     /* 63 fits - run overnight                     */
DO_SYNTH  = 0;

use data.tmatrix;
read all var _num_ into P;
close data.tmatrix;

nd0 = (Rdim-1)*Rdim;
if ncol(P) = nd0+1 then P = P[, 2:(nd0+1)];   /* drop index column */
if ncol(P) = nd0   then P = P`;               /* ensure d x T      */
nd = nrow(P);  T = ncol(P);
print "Data dimensions (expect 110 x 192)" nd T;

/* ============ 2. Modules ========================================= */

/* Column-major vec and its inverse, as in Section 1.5.1.
   SHAPE fills ROW by row, hence the transposes:
   invvec: v -> (R-1) x R with M[i,j] = v[(j-1)(R-1)+i]
   vecm  : M -> column vector, stacking the COLUMNS of M
   (do not use COLVEC for this: COLVEC stacks the rows)              */
start invvec(v, Rdim);
   return( shape(v, Rdim, Rdim-1)` );
finish;

start vecm(M);
   return( shape(M`, nrow(M)*ncol(M), 1) );
finish;

/* Cumulative tails: C[i,j] = sum_{l>=j} M[i,l]; extra column of 0s */
start cumcols(M);
   nR = nrow(M);  nC = ncol(M);
   C = j(nR, nC+1, 0);
   do jj = nC to 1 by -1;
      C[,jj] = C[,jj+1] + M[,jj];
   end;
   return(C);
finish;

start probit_clip(M);
   B = M;
   B = choose(B < 1e-8,   1e-8,   B);
   B = choose(B > 1-1e-8, 1-1e-8, B);
   return( probit(B) );
finish;

/* AR(1) penalty matrix, built symmetric:
   a'R a = sum_{t=1}^{T-1} (c_{t+1} - w c_t)^2,  c = centred codings */
start regmatrix(Wk, T);
   Mat = j(T,T,0);
   Mat[1,1] = Wk##2;
   do i = 2 to T-1;
      Mat[i,i]     =  1 + Wk##2;
      Mat[i,i-1]   = -Wk;
      Mat[i-1,i]   = -Wk;
   end;
   Mat[T,T]   = 1;
   Mat[T,T-1] = -Wk;
   Mat[T-1,T] = -Wk;
   aux = I(T) - j(T,T,1/T);
   return( aux*Mat*aux );
finish;

/* Constraints for one atom:
   M^E: M_{i,>=j} <= M_{i+1,>=j}, i=1..R-2, j=2..R
   M^S: row sums = 1 (equalities); entries >= 0 via bounds          */
start build_constraints(Rdim, G, h, Q, s);
   nd = (Rdim-1)*Rdim;
   nm = (Rdim-2)*(Rdim-1);
   G = j(nm, nd, 0);  r = 0;
   do i = 1 to Rdim-2;
      do jj = 2 to Rdim;
         r = r + 1;
         do l = jj to Rdim;
            G[r, (l-1)*(Rdim-1)+i]   =  1;
            G[r, (l-1)*(Rdim-1)+i+1] = -1;
         end;
      end;
   end;
   h = j(nm, 1, 0);
   Q = j(Rdim-1, nd, 0);
   do i = 1 to Rdim-1;
      do jj = 1 to Rdim;
         Q[i, (jj-1)*(Rdim-1)+i] = 1;
      end;
   end;
   s = j(Rdim-1, 1, 1);
finish;

/* Idealised TTC matrix of Fig. 1 / Fig. 7a, rows normalised to 1 */
start ideal_ttc(Rdim);   /* Rdim unused: IML modules need >= 1 argument */
   Pttc = {71.48 17.87  5.36  2.38  1.25  0.71  0.43  0.26  0.15  0.08 0.03,
           16.01 57.62 14.41  5.69  2.80  1.54  0.89  0.52  0.30  0.16 0.06,
            5.05 15.14 53.85 13.46  5.89  3.03  1.68  0.96  0.54  0.28 0.11,
            2.45  6.52 14.67 51.35 12.84  5.87  3.06  1.68  0.92  0.47 0.18,
            1.45  3.61  7.23 14.46 49.57 12.39  5.74  2.95  1.55  0.76 0.30,
            0.96  2.31  4.34  7.71 14.46 48.19 12.05  5.51  2.71  1.29 0.48,
            0.70  1.63  2.94  4.90  8.16 14.69 47.00 11.75  5.14  2.28 0.82,
            0.54  1.24  2.18  3.48  5.44  8.71 15.24 45.71 11.43  4.51 1.52,
            0.45  1.02  1.75  2.73  4.09  6.14  9.55 16.38 43.67 10.92 3.28,
            0.43  0.95  1.60  2.43  3.55  5.11  7.46 11.36 19.17 38.35 9.59};
   Pttc = Pttc / Pttc[,+];
   return(Pttc);
finish;

/* largest step a in (0,1] with v + a*dv >= 0                        */
start maxstep(v, dv);
   a   = 1;
   idx = loc(dv < 0);
   if ncol(idx) > 0 then a = min(1, min(-v[idx] / dv[idx]));
   return(a);
finish;

/* Convex QP by a primal-dual interior-point method (Mehrotra):
      min 0.5 x`Hq x + cq`x   s.t.  Aeq x = beq (if hasEq),  Ain x <= bvec
   Outputs x (solution) and nit (iterations used).                    */
start qp_ipm(x, nit, Hq, cq, Aeq, beq, Ain, bvec, x0, hasEq);
   n = nrow(cq);  m = nrow(bvec);
   x  = x0;
   sl = (bvec - Ain*x) <> 1;              /* slacks   > 0               */
   zd = j(m, 1, 1);                       /* duals    > 0               */
   p  = 0;
   if hasEq then do;  p = nrow(beq);  yd = j(p, 1, 0);  end;
   conv = 0;  nit = 0;
   do it = 1 to 60 until(conv);
      nit = it;
      rd = Hq*x + cq + Ain`*zd;
      ri = Ain*x + sl - bvec;
      pri = max(abs(ri));
      if hasEq then do;
         rd  = rd + Aeq`*yd;
         re  = Aeq*x - beq;
         pri = max(pri, max(abs(re)));
      end;
      mu = (sl`*zd) / m;
      if (mu < 1e-10 & pri < 1e-9 & max(abs(rd)) < 1e-6#(1+max(abs(cq))))
         | mu < 1e-13 then conv = 1;
      else do;
         /* Newton system solved by Cholesky + Schur complement, never
            by inverting the full KKT matrix (it becomes numerically
            singular near the solution, where some z/s -> infinity)    */
         Wd = (zd / sl) <> 1e-12;
         Wd = Wd >< 1e12;
         Hb = Hq + Ain` * (Wd # Ain);          /* positive definite   */
         U  = root(Hb);                        /* Hb = U`*U           */
         if hasEq then do;
            HiE = trisolv(1, U, trisolv(2, U, Aeq`));   /* Hb^-1 Aeq` */
            Sc  = Aeq * HiE;                            /* p x p      */
         end;

         /* predictor (affine) direction */
         rc  = sl # zd;
         rhs = -rd - Ain`*(Wd#ri - rc/sl);
         h1  = trisolv(1, U, trisolv(2, U, rhs));
         if hasEq then do;
            dy = solve(Sc, Aeq*h1 + re);
            dx = h1 - HiE*dy;
         end;
         else dx = h1;
         ds = -ri - Ain*dx;
         dz = (-rc - zd#ds) / sl;
         aa  = min(maxstep(sl, ds), maxstep(zd, dz));
         mua = ((sl + aa#ds)` * (zd + aa#dz)) / m;
         sig = (mua / mu)##3;

         /* corrector direction */
         rc  = sl#zd + ds#dz - sig#mu;
         rhs = -rd - Ain`*(Wd#ri - rc/sl);
         h1  = trisolv(1, U, trisolv(2, U, rhs));
         if hasEq then do;
            dy = solve(Sc, Aeq*h1 + re);
            dx = h1 - HiE*dy;
         end;
         else dx = h1;
         ds = -ri - Ain*dx;
         dz = (-rc - zd#ds) / sl;
         aa = min(1, 0.99#min(maxstep(sl, ds), maxstep(zd, dz)));

         x  = x  + aa#dx;
         sl = sl + aa#ds;
         zd = zd + aa#dz;
         if hasEq then yd = yd + aa#dy;
      end;
   end;
finish;

/* Algorithm 1: alternating updates of codings, atoms and W.
   Outputs (by reference): D, A, W, trc                               */
start dl_fit(P, K, lambda, maxiter, Rdim, G, h, Q, s,
             D, A, W, trc, verbose);
   nd = nrow(P);  T = ncol(P);
   call randseed(42);
   u  = j(T,1,.);  call randgen(u, "Uniform");
   pr = u || T(1:T);  call sort(pr, 1);
   idxK = pr[1:K, 2];
   D = P[, idxK];                        /* K random observed matrices */
   A = j(K, T, 0);
   W = j(K, 1, 0.5);

   I_d = I(nd);  I_T = I(T);
   AinA = G // (-I_d);                   /* M^E rows and -x <= 0       */
   binA = h // j(nd, 1, 0);
   AinC = -I_T;                          /* codings >= 0               */
   binC = j(T, 1, 0);
   trc  = j(maxiter, 4, .);
   maxnit = 0;

   do it = 1 to maxiter;

      /* ---- codings: Proposition 2 / Eq. (14) ---- */
      do kk = 1 to K;
         Ptil = P - D*A + D[,kk]*A[kk,];
         ssd  = D[,kk]` * D[,kk];
         Rk   = regmatrix(W[kk], T);
         Hq   = 2#ssd#I_T + lambda#(Rk + Rk`);
         cq   = -2 # (Ptil` * D[,kk]);
         x0   = A[kk,]` <> 0;
         run qp_ipm(xr, nit, Hq, cq, 0, 0, AinC, binC, x0, 0);
         A[kk,] = (xr <> 0)`;
         maxnit = max(maxnit, nit);
      end;

      /* ---- atoms: Proposition 1 / Eq. (10) ----
         objective = s0*||d - y||^2 + const with y = Ptil*a / s0,
         i.e. a projection of y onto Omega (Hessian = identity)        */
      do kk = 1 to K;
         Ptil = P - D*A + D[,kk]*A[kk,];
         s0   = A[kk,] * A[kk,]`;
         if s0 > 1e-12 then do;
            yv = Ptil * A[kk,]` / s0;
            run qp_ipm(xr, nit, I_d, -yv, Q, s, AinA, binA, D[,kk], 1);
            D[,kk] = xr <> 0;
            maxnit = max(maxnit, nit);
         end;
         else do;
            file log;
            put "NOTE: atom unused at iter " it 4.0 " atom " kk 2.0;
         end;
      end;

      /* ---- AR coefficients: Remark 1 (bounded version) ---- */
      do kk = 1 to K;
         ak  = colvec(A[kk,]);  ca = ak - ak[:];
         nom = sum(ca[2:T] # ca[1:(T-1)]);
         n1  = ssq(ca[2:T]);
         n2  = ssq(ca[1:(T-1)]);
         if n1#n2 > 0 then W[kk] = nom / sqrt(n1#n2);
      end;

      /* ---- objective of Eq. (4) ---- */
      reco = ssq(P - D*A);
      reg  = 0;
      do kk = 1 to K;
         ak  = colvec(A[kk,]);  ca = ak - ak[:];
         reg = reg + ssq(ca[2:T] - W[kk]#ca[1:(T-1)]);
      end;
      trc[it,] = it || reco || reg || (reco + lambda#reg);
      if verbose & (mod(it,10) = 0 | it = 1) then do;
         file log;
         put "PROGRESS iter " it 4.0 "  reco " reco 14.8 "  reg " reg 14.8
             "  max IPM its " maxnit 3.0;
         maxnit = 0;
      end;
   end;
finish;

/* Gaussian Copula estimation (Section 4.2). Outputs a2, rho, w. */
start gc_fit(Ptr, Rdim, j0, a2, rho, w);
   Ttr  = ncol(Ptr);
   Mbar = j(Rdim-1, Rdim, 0);
   do t = 1 to Ttr;
      Mbar = Mbar + invvec(Ptr[,t], Rdim);
   end;
   Mbar = Mbar / Ttr;
   Cb   = cumcols(Mbar);
   w    = probit_clip(Cb[, j0:Rdim]);
   wc   = w - w[:];
   num = 0;  den = 0;
   do t = 1 to Ttr;
      Ct  = cumcols(invvec(Ptr[,t], Rdim));
      ut  = probit_clip(Ct[, j0:Rdim]);
      num = num + sum((ut - ut[:]) # wc);
      den = den + ssq(wc);
   end;
   a2 = num / den;
   if a2 > 1 then rho = sqrt(1 - 1/(a2##2));
   else rho = 0;
finish;

/* GC reconstruction RMSE and Z-hat (Eqs. 19-21). Outputs rmse, Zhat. */
start gc_rmse(Ptr, Rdim, j0, a2, rho, w, rmse, Zhat);
   Ttr  = ncol(Ptr);
   wbar = w[:];
   sse  = 0;
   Zhat = j(Ttr, 1, .);
   do t = 1 to Ttr;
      Mt  = invvec(Ptr[,t], Rdim);
      Ct  = cumcols(Mt);
      ut  = probit_clip(Ct[, j0:Rdim]);
      a1t = ut[:] - a2#wbar;
      if rho > 0 then Zhat[t] = sqrt(1-rho##2)/rho # a1t;
      uh  = a1t + a2#w;
      if j0 = 2 then uh = j(Rdim-1,1,1e10) || uh;
      uh  = uh || j(Rdim-1,1,-1e10);
      Ph  = cdf("Normal", uh[,1:Rdim])
          - cdf("Normal", uh[,2:(Rdim+1)]);
      sse = sse + ssq(Mt - Ph);
   end;
   rmse = sqrt(sse / Ttr);
finish;

/* Synthetic RMM generator (Section 4.4). Outputs Psyn, Z. */
start synth_gen(Rdim, Tsyn, kappa, rho, Psyn, Z);
   Pttc = ideal_ttc(Rdim);
   Cb = cumcols(Pttc);
   w  = probit_clip(Cb[, 1:Rdim]);
   w[,1] = 1e10;
   sc = sqrt(1 - rho##2);
   call randseed(123);
   Z = j(Tsyn,1,.);  call randgen(Z, "Normal");
   do t = 2 to Tsyn;
      Z[t] = kappa#Z[t-1] + sqrt(1-kappa##2)#Z[t];
   end;
   Psyn = j((Rdim-1)*Rdim, Tsyn, .);
   do t = 1 to Tsyn;
      u = ((rho#Z[t] + w) / sc) || j(Rdim-1,1,-1e10);
      M = cdf("Normal", u[,1:Rdim]) - cdf("Normal", u[,2:(Rdim+1)]);
      Nse = j(Rdim-1, Rdim, .);  call randgen(Nse, "Uniform");
      M = M # (1 + (2#Nse - 1)#0.01);
      M = M / M[,+];
      Psyn[,t] = vecm(M);                /* column-major vec           */
   end;
finish;

/* ============ 3. Train/test split and main fit ==================== */
n_test = int(0.2*T);
Ttr    = T - n_test;
Ptrain = P[, 1:Ttr];
Ptest  = P[, (Ttr+1):T];
print "Train / test sizes" Ttr n_test;

run build_constraints(Rdim, G, h, Q, s);
run dl_fit(Ptrain, K, lambda, maxiter, Rdim, G, h, Q, s,
           D, A, W, trc, 1);

RMSE = sqrt(ssq(Ptrain - D*A) / Ttr);
print "Reconstruction RMSE on PTrain" RMSE,
      "AR coefficients W" W;

do kk = 1 to K;
   Mk  = invvec(D[,kk], Rdim);
   Ck  = cumcols(Mk);
   viol = max(Ck[1:(Rdim-2),2:Rdim] - Ck[2:(Rdim-1),2:Rdim]);
   print kk (max(abs(Mk[,+]-1)))[label="max|rowsum-1|"]
           (min(Mk))[label="min entry"]
           viol[label="max M^E violation"];
end;

Ats = j(K*(Rdim-1)*Rdim, 4, .);  r = 0;
do kk = 1 to K;
   Mk = invvec(D[,kk], Rdim);
   do i = 1 to Rdim-1;
      do jj = 1 to Rdim;
         r = r + 1;
         Ats[r,] = kk || i || jj || 100#Mk[i,jj];
      end;
   end;
end;
create work.atoms from Ats[colname={"Atom" "Row" "Col" "Value"}];
append from Ats;  close work.atoms;

cn = "t" || ("C1":("C"+strip(char(K))));
Cd = T(1:Ttr) || A`;
create work.codings from Cd[colname=cn];
append from Cd;  close work.codings;

create work.trace from trc[colname={"Iter" "Recon" "Reg" "Objective"}];
append from trc;  close work.trace;

/* ============ 4. lambda = 0 fit for PACF check ==================== */
run dl_fit(Ptrain, K, 0, maxiter, Rdim, G, h, Q, s,
           D0, A0, W0, tr0, 0);
Cd0 = T(1:Ttr) || A0`;
create work.codings_l0 from Cd0[colname=cn];
append from Cd0;  close work.codings_l0;

/* ============ 5. Table 3 ========================================== */
if DO_TABLE3 = 1 then do;
   lams = {0, 0.1, 0.5, 1};
   rm = j(4, 2, .);
   do i = 1 to 4;
      run dl_fit(Ptrain, 2, lams[i], maxiter, Rdim, G, h, Q, s,
                 Dt, At, Wt, trt, 0);
      rm[i,1] = lams[i];
      rm[i,2] = sqrt(ssq(Ptrain - Dt*At) / Ttr);
   end;
   print "Table 3: DL RMSE, K=2 (paper 0.304-0.307)"
         rm[colname={"lambda" "RMSE"}];

   run gc_fit(Ptrain, Rdim, 1+GC_SKIP1, a2t, rhot, wgc);
   run gc_rmse(Ptrain, Rdim, 1+GC_SKIP1, a2t, rhot, wgc,
               rmsegc, Zhat);
   print "GC RMSE on PTrain (paper 0.527)" rmsegc,
         "GC a2 and rho (paper rho = 0.66)" a2t rhot;
   Zd = T(1:Ttr) || Zhat;
   create work.zhat from Zd[colname={"t" "Zhat"}];
   append from Zd;  close work.zhat;
end;

/* ============ 6. Algorithm 2 grid (Table 1) ======================= */
if DO_SELECT = 1 then do;
   Ks    = 2:10;
   lamsS = {0.01 0.1 0.5 1 3 5 10};
   maxsel = 500; /*used 100 to test now use 500*/
   Ltab = j(ncol(Ks), ncol(lamsS), .);
   do ik = 1 to ncol(Ks);
      do il = 1 to ncol(lamsS);
         Kc = Ks[ik];
         run dl_fit(Ptrain, Kc, lamsS[il], maxsel, Rdim, G, h, Q, s,
                    Dt, At, Wt, tr2, 0);
         Ate  = solve(Dt`*Dt, Dt`*Ptest);
         Tte  = ncol(Ate);
         abar = At[,:];
         mu   = (1 - Wt) # abar;
         dev  = At - repeat(abar, 1, Ttr);
         vark = ((dev##2)[,+] / (Ttr-1)) # (1 - Wt##2);
         ll   = j(Kc, 1, .);
         do kk = 1 to Kc;
            if vark[kk] > 0 then do;
               resid = Ate[kk,2:Tte]`
                     - (mu[kk] + Wt[kk]#Ate[kk,1:(Tte-1)]`);
               ll[kk] = -ssq(resid)/(2#vark[kk])
                        - (Tte-1)#log(sqrt(vark[kk]));
            end;
         end;
         Ltab[ik, il] = ll[:];
      end;
   end;
   print "Table 1: criterion L (rows K=2..10, cols lambda)" Ltab;
end;

/* ============ 7. Synthetic comparison (Table 4) =================== */
if DO_SYNTH = 1 then do;
   rho_syn = 0.66;
   run synth_gen(Rdim, 100, 0.93, rho_syn, Psyn, Zs);
   lams = {0, 0.1, 0.5, 1};
   rs = j(4, 2, .);
   do i = 1 to 4;
      run dl_fit(Psyn, 2, lams[i], maxiter, Rdim, G, h, Q, s,
                 Ds, As, Ws, trs, 0);
      rs[i,1] = lams[i];
      rs[i,2] = sqrt(ssq(Psyn - Ds*As) / 100);
   end;
   run gc_fit(Psyn, Rdim, 2, a2y, rhoy, wy);
   run gc_rmse(Psyn, Rdim, 2, a2y, rhoy, wy, rmse_gc_s, Zy);
   print "Table 4 synthetic: DL RMSE (paper 0.117-0.125)" rs,
         "GC RMSE (paper 0.116)" rmse_gc_s,
         "GC rho on synthetic" rhoy;
end;

quit;

/* ============ 8. Clustering, PACF, figures ======================== */
data work.codings;
   set work.codings;
   date = intnx('month', '01JAN2004'd, t-1);
   format date monyy7.;
run;

proc stdize data=work.codings out=work.cod_std;
   var C1-C3;
run;
proc fastclus data=work.cod_std out=work.clus
              maxc=3 maxiter=100 noprint;
   var C1-C3;
run;

data work.clus2;
   merge work.codings work.clus(keep=t cluster);
   by t;
run;
proc means data=work.clus2 noprint nway;
   class cluster;
   var C1-C3;
   output out=work.cmean mean=C1-C3;
run;
data work.cmean;
   set work.cmean;
   array c{3} C1-C3;
   tot = sum(of C1-C3);
   do i = 1 to 3;  c{i} = 100*c{i}/tot;  end;
   drop i tot _TYPE_;
run;
proc print data=work.cmean noobs; run;

/* Fig 5: regimes over time                                            */
proc sgplot data=work.clus2;
   scatter x=date y=cluster / group=cluster;
run;

/* Fig 2: PACF of the lambda = 0 codings                               */
proc arima data=work.codings_l0;
   identify var=C1 nlag=10;
run;
   identify var=C2 nlag=10;
run;
   identify var=C3 nlag=10;
run;
quit;

/* Fig 3: atoms as heat maps (rating 1 at the top)                     */
proc sgpanel data=work.atoms;
   panelby Atom / columns=3;
   heatmapparm x=Col y=Row colorresponse=Value;
   rowaxis reverse;
run;

/* Fig 4: codings over time                                            */
proc sgplot data=work.codings;
   series x=date y=C1;
   series x=date y=C2;
   series x=date y=C3;
run;

/* Fig 6: Z-hat from the GC model                                      */
proc sgplot data=work.zhat;
   histogram Zhat;
run;

/* convergence of Algorithm 1                                          */
proc sgplot data=work.trace;
   series x=Iter y=Objective;
run;
