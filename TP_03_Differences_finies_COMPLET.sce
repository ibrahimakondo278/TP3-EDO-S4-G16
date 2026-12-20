// =====================================================================
// TP 03 - Methodes numeriques 2 (S4) - Institut 2iE - Dr Babacar LEYE
// GROUPE 16 : KONDO Ibrahim (20240844), SINARE Amar Djalil (20240853),
//            ZONGO Wendabnoma Ezekiel (20240034)

// =====================================================================
clc;
if exists("GRAPHIQUES")==0 then GRAPHIQUES=%t; end
ici=get_absolute_file_path("TP_03_Differences_finies_COMPLET.sce");
sortie=ici+"resultats_TP03"+filesep();
if ~isdir(sortie) then mkdir(sortie); end

// ---------------------------------------------------------------------
// Outils
// ---------------------------------------------------------------------
function ecrire_csv(fichier,entete,M)
    // CSV avec une ligne d'en-tete (separateur virgule, point decimal)
    fd=mopen(fichier,"w");
    mfprintf(fd,"%s\n",entete);
    fmt=strcat(emptystr(1,size(M,2))+"%.12g",",")+"\n";
    mfprintf(fd,fmt,M);
    mclose(fd);
endfunction

// ---------------------------------------------------------------------
// 1) Poisson 1D : -u''=f sur [0,1], u(0)=alpha, u(1)=beta
// ---------------------------------------------------------------------
function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    fx=f(x(2:N));
    if or(size(fx)<>[n 1]) | ~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then error("f doit renvoyer un vecteur colonne reel fini de N-1 valeurs"); end
    // A=tridiag(-1,2,-1) sans facteur 1/h^2 ; b=h^2*f ; bords ajoutes une seule fois
    A=diag(2*ones(n,1))-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    b=h^2*fx; b(1)=b(1)+alpha; b(n)=b(n)+beta;
    Uint=A\b;                         // pas d'inverse calculee
    U=[alpha;Uint;beta];
    // residu du systeme Ah*U-F avec Ah=A/h^2
    rho=norm((A*Uint-b)/h^2,%inf);
endfunction

// ---------------------------------------------------------------------
// 2) Chaleur FTCS : u_t=u_xx, bords nuls
// ---------------------------------------------------------------------
function [x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,epsilon)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier >=3"); end
    if size(T,"*")<>1 | ~isreal(T) | T<=0 | isnan(T) | isinf(T) then error("T doit etre fini et strictement positif"); end
    if size(rcible,"*")<>1 | ~isreal(rcible) | rcible<=0 | isnan(rcible) | isinf(rcible) then error("rcible doit etre fini et strictement positif"); end
    if size(epsilon,"*")<>1 | ~isreal(epsilon) | isnan(epsilon) | isinf(epsilon) then error("epsilon doit etre un scalaire fini"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(rcible*h^2)); dt=T/m; r=dt/h^2;
    U=sin(%pi*x)+epsilon*sin((N-1)*%pi*x); U(1)=0; U($)=0;
    histoire=zeros(m+1,2); histoire(1,:)=[0,norm(U,%inf)];
    for j=1:m
        // mise a jour simultanee : Unouveau est un tableau distinct de U
        Unouveau=U;
        Unouveau(2:N)=U(2:N)+r*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        Unouveau(1)=0; Unouveau($)=0;
        U=Unouveau;
        histoire(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction

// ---------------------------------------------------------------------
// 3) Ondes 1D : u_tt=u_xx (c=1), bords fixes, vitesse initiale nulle
// ---------------------------------------------------------------------
function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    if size(N,"*")<>1 | ~isreal(N) | isnan(N) | isinf(N) | N<3 | N<>floor(N) then error("N entier fini >=3 requis"); end
    if size(T,"*")<>1 | ~isreal(T) | isnan(T) | isinf(T) | T<=0 then error("T reel fini positif requis"); end
    if size(nucible,"*")<>1 | ~isreal(nucible) | isnan(nucible) | isinf(nucible) | nucible<=0 then error("Courant cible reel fini positif requis"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(nucible*h)); dt=T/m; nu=dt/h;
    U0=g(x);
    if or(size(U0)<>[N+1,1]) | ~isreal(U0) | or(isnan(U0)) | or(isinf(U0)) then error("g doit renvoyer N+1 valeurs reelles finies en colonne"); end
    if max(abs(U0([1,$])))>1d-12 then error("donnee initiale incompatible avec les bords fixes"); end
    U0(1)=0; U0($)=0;
    W=zeros(N+1,m+1); H=zeros(m+1,2);
    W(:,1)=U0; H(1,:)=[0,norm(U0,%inf)];
    // premier pas : Taylor avec vitesse nulle -> facteur 1/2
    courant=U0;
    courant(2:N)=U0(2:N)+0.5*nu^2*(U0(1:N-1)-2*U0(2:N)+U0(3:N+1));
    courant(1)=0; courant($)=0;
    W(:,2)=courant; H(2,:)=[dt,norm(courant,%inf)];
    ancien=U0;
    for j=2:m
        // schema centre : trois niveaux distincts ancien / courant / suivant
        suivant=zeros(N+1,1);
        suivant(2:N)=2*courant(2:N)-ancien(2:N)+nu^2*(courant(1:N-1)-2*courant(2:N)+courant(3:N+1));
        ancien=courant; courant=suivant;
        W(:,j+1)=courant; H(j+1,:)=[j*dt,norm(courant,%inf)];
    end
    U=courant;
endfunction

// Fonctions sources et donnees initiales
deff("y=zero(x)","y=zeros(x)");
deff("y=deux(x)","y=2*ones(x)");
deff("y=source(x)","y=%pi^2*sin(%pi*x)");
deff("y=source_transfert(x)","y=4*%pi^2*sin(2*%pi*x)");
deff("y=mode1(x)","y=sin(%pi*x)");
deff("y=pulse05(x)","y=max(1-((x-0.5)/0.12).^2,0).^3");   // impulsion du TD3/CM
deff("y=pulse04(x)","y=max(1-((x-0.4)/0.12).^2,0).^3");   // transfert Q13
deff("y=modeperturbe(x)","y=sin(%pi*x)+1d-6*sin(39*%pi*x)");
deff("y=mauvais_bord(x)","y=ones(x)");

// =====================================================================
// Q1 : N=4, f=2, alpha=0, beta=1
// Systeme (x h^2) : [2 -1 0;-1 2 -1;0 -1 2]U = [1/8 ; 1/8 ; 1/8+1]
// =====================================================================
B=[2 -1 0;-1 2 -1;0 -1 2]; bq1=[1/8;1/8;9/8];
assert_checktrue(norm(B*[7/16;3/4;15/16]-bq1,%inf)<1d-14);
[x,U,rho]=poisson1d(4,deux,0,1);
assert_checktrue(norm(U(2:4)-[7/16;3/4;15/16],%inf)<1d-12);
assert_checktrue(norm(U-(2*x-x.^2),%inf)<1d-12);
mprintf("Q1  U interieur = %.6f %.6f %.6f (attendu 7/16, 3/4, 15/16)\n",U(2),U(3),U(4));

// =====================================================================
// Q2 : tests affine et quadratique (N=4,10,20), tailles et bords
// =====================================================================
mprintf("\nQ2 tests (erreur < 1e-10 exigee)\n");
tabQ2=[];
for N=[4 10 20]
    [x,U,rho]=poisson1d(N,zero,1,3); ea=norm(U-(1+2*x),%inf);
    assert_checktrue(ea<1d-10 & and(size(U)==[N+1 1]) & U(1)==1 & U($)==3);
    [x,U,rho]=poisson1d(N,deux,0,1); eq=norm(U-(2*x-x.^2),%inf);
    assert_checktrue(eq<1d-10 & and(size(U)==[N+1 1]) & U(1)==0 & U($)==1);
    tabQ2=[tabQ2;N,ea,eq];
    mprintf("  N=%2d  erreur affine=%.2e  erreur quadratique=%.2e\n",N,ea,eq);
end
// Transfert : u*=1+2x+sin(2 pi x) -> f=-u*''=4 pi^2 sin(2 pi x), u*(0)=1, u*(1)=3
mprintf("\nTransfert u*=1+2x+sin(2 pi x), f=4 pi^2 sin(2 pi x), alpha=1, beta=3\n");
Ns=[20 40 80]; tabTr=zeros(3,4);
for k=1:3
    N=Ns(k); [x,U,rho]=poisson1d(N,source_transfert,1,3);
    tabTr(k,1:3)=[N,1/N,norm(U-(1+2*x+sin(2*%pi*x)),%inf)];
end
tabTr(1:2,4)=log(tabTr(1:2,3)./tabTr(2:3,3))/log(2); tabTr(3,4)=%nan;
assert_checktrue(and(tabTr(:,3)>1d-6) & and(abs(tabTr(1:2,4)-2)<0.02));
for k=1:3; mprintf("  N=%3d E_inf=%.4e p=%.4f\n",tabTr(k,1),tabTr(k,3),tabTr(k,4)); end

// =====================================================================
// Q3/Q4 : f=pi^2 sin(pi x), alpha=beta=0, reference u=sin(pi x)
// Tableau officiel N=20,40,80 : N,h,Einf,E2h,pN,rho ; pN=log(E(N)/E(2N))/log2
// =====================================================================
Ns=[20 40 80]; tab=zeros(3,6);
for k=1:3
    N=Ns(k); [x,U,rho]=poisson1d(N,source,0,0); er=U-sin(%pi*x);
    tab(k,:)=[N,1/N,norm(er,%inf),sqrt((1/N)*sum(er(2:N).^2)),%nan,rho];
end
tab(1:2,5)=log(tab(1:2,3)./tab(2:3,3))/log(2);
assert_checktrue(abs(tab(1,3)-2.06d-3)<1d-5);          // controle independant du sujet
assert_checktrue(and(abs(tab(1:2,5)-2)<0.01));
assert_checktrue(and(tab(:,6)<1d-7));
mprintf("\nQ3 tableau de convergence Poisson\n   N       h          Einf        E2h        pN       rho\n");
for k=1:3; mprintf("  %3d  %.6f  %.4e  %.4e  %.4f  %.2e\n",tab(k,1),tab(k,2),tab(k,3),tab(k,4),tab(k,5),tab(k,6)); end
ecrire_csv(sortie+"convergence_poisson.csv","N,h,E_inf,E_2h,p_N,rho_inf",tab);

// =====================================================================
// Q5/Q6 : controles a la main FTCS
// =====================================================================
[x,U,r,H,dt]=chaleurFTCS(4,0.4/16,0.4,0);       // un seul pas, r=0.4
assert_checktrue(size(H,1)==2 & abs(r-0.4)<1d-14 & abs(U(3)-0.765685424949238)<1d-12);
mprintf("\nQ5 centre apres 1 pas = %.10f (attendu 0.7656854249)\n",U(3));
V=[0;0;1;0;0];
for s=1:2
    Vn=V; Vn(2:4)=V(2:4)+0.4*(V(1:3)-2*V(2:4)+V(3:5)); V=Vn;   // correct
end
Vp=[0;0;1;0;0];
for s=1:2
    for i=2:4; Vp(i)=Vp(i)+0.4*(Vp(i-1)-2*Vp(i)+Vp(i+1)); end  // en place : FAUX
end
assert_checktrue(abs(V(3)-0.36)<1d-12 & abs(Vp(3)-0.36)>0.1);
mprintf("Q6 centre apres 2 pas = %.4f (attendu 0.36) ; mise a jour en place = %.4f (faux)\n",V(3),Vp(3));

// =====================================================================
// Q7 : N=20, T=0.1, rcible=0.4 ; profils a 0, 0.025, 0.05, 0.1 (temps exacts)
// =====================================================================
x=(0:20)'/20; profils=[x,sin(%pi*x)];
for T=[0.025 0.05 0.1]
    [x,U,r,H,dt]=chaleurFTCS(20,T,0.4,0);
    assert_checktrue(abs(H($,1)-T)<1d-14);
    assert_checktrue(min(U)>=-1d-12 & max(U)<=1+1d-12);
    profils=[profils,U];
end
uex=exp(-%pi^2*0.1)*sin(%pi*x); eQ7=norm(U-uex,%inf);
mprintf("\nQ7 r=%.4f dt=%.4e E_inf(T=0.1)=%.4e ; 0<=U<=1 verifie\n",r,dt,eQ7);
profils=[profils,uex];

// =====================================================================
// Q8 : instabilite, N=20, U0=sin(pi x)+1e-6 sin(19 pi x), r 0.4 vs 0.6
// =====================================================================
[xs,Us,rs,Hs,dts]=chaleurFTCS(20,0.1,0.4,1d-6);
[xi,Ui,ri,Hi,dti]=chaleurFTCS(20,0.1,0.6,1d-6);
Gs=1-4*rs*sin(19*%pi/40)^2; Gi=1-4*ri*sin(19*%pi/40)^2;
assert_checktrue(abs(Gs)<1 & abs(Gi)>1 & Hi($,2)>100 & abs(Hi($,1)-0.1)<1d-14);
mprintf("\nQ8 rcible=0.4 : m=%d r=%.4f G19=%.4f norme finale=%.3e (stable)\n",size(Hs,1)-1,rs,Gs,Hs($,2));
mprintf("   rcible=0.6 : m=%d r=%.4f G19=%.4f norme finale=%.3e (INSTABLE)\n",size(Hi,1)-1,ri,Gi,Hi($,2));

// =====================================================================
// Q9 : convergence stable, epsilon=0, rcible=0.4, N=20,40,80, T=0.1
// =====================================================================
Ns=[20 40 80]; tabT=zeros(3,6);
for k=1:3
    N=Ns(k); [x,U,r,H,dt]=chaleurFTCS(N,0.1,0.4,0);
    tabT(k,:)=[N,1/N,dt,r,norm(U-exp(-%pi^2*0.1)*sin(%pi*x),%inf),%nan];
end
tabT(1:2,6)=log(tabT(1:2,5)./tabT(2:3,5))/log(2);
assert_checktrue(and(abs(tabT(1:2,6)-2)<0.03) & and(tabT(:,4)<=0.5));
mprintf("\nQ9 FTCS stable : p = %.4f ; %.4f\n",tabT(1,6),tabT(2,6));

// =====================================================================
// Q11 : initialisation et tests independants des ondes
// =====================================================================
[x,U,nu,H,dt,W]=ondes1d(4,0.2,0.8,mode1);
assert_checktrue(abs(U(3)-0.81254834)<1d-8 & and(size(W)==[5 2]) & abs(nu-0.8)<1d-14);
centreQ11=U(3);
[x,U0,nu,H,dt,W0]=ondes1d(20,0.4,0.8,zero);
assert_checktrue(max(abs(W0))==0);
[x,U,nu,H,dt,W]=ondes1d(20,0.4,0.8,mode1);
assert_checktrue(max(abs(W([1,$],:)))==0 & and(size(W)==[21 size(H,1)]));
assert_checktrue(execstr("[x,U,nu,H,dt,W]=ondes1d(20,0.4,0.8,mauvais_bord)","errcatch")<>0);
mprintf("\nQ11 centre=%.8f (attendu 0.81254834) ; g=0 ; bords nuls ; taille W ; refus bord : OK\n",centreQ11);

// =====================================================================
// Q12 : convergence et phase, N=20,40,80, T=0.4, nucible=0.8
// =====================================================================
Ns=[20 40 80]; tabO=zeros(3,6);
for k=1:3
    N=Ns(k); [x,U,nu,H,dt,W]=ondes1d(N,0.4,0.8,mode1);
    tabO(k,:)=[N,1/N,dt,nu,norm(U-cos(%pi*0.4)*sin(%pi*x),%inf),%nan];
    assert_checktrue(nu<=1 & abs(H($,1)-0.4)<1d-12);
end
tabO(1:2,6)=log(tabO(1:2,5)./tabO(2:3,5))/log(2);
assert_checktrue(and(abs(tabO(1:2,6)-2)<0.02));
mprintf("\nQ12 ondes : p = %.4f ; %.4f\n",tabO(1,6),tabO(2,6));
ecrire_csv(sortie+"convergence_ondes.csv","N,h,dt,nu,E_inf,p_N",tabO);
x=(0:80)'/80; profO=[x,mode1(x)];
for T=[0.25 0.5 0.75]
    [x,U,nu,H,dt,W]=ondes1d(80,T,0.8,mode1);   // chaque temps atteint exactement
    profO=[profO,U];
end

// =====================================================================
// Q13 : impulsion compacte (TD3), N=200, nucible=0.8
// support [x0-0.12 ; x0+0.12], c=1 : d'Alembert valable tant que
// x0-0.12-t>=0 et x0+0.12+t<=1 (aucun front n'a touche un bord).
// =====================================================================
x=(0:200)'/200; profP=[x,pulse05(x)]; refP=[x,pulse05(x)]; errP=[];
for T=[0.05 0.1 0.15 0.2]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse05);
    ex=0.5*(pulse05(x-T)+pulse05(x+T));
    profP=[profP,U]; refP=[refP,ex]; errP=[errP;T,dt,nu,norm(U-ex,%inf)];
end
assert_checktrue(max(errP(:,4))<0.02);
mprintf("\nQ13 centre 0.5 : erreur max vs d''Alembert sur t<=0.2 = %.3e\n",max(errP(:,4)));
// Transfert : centre 0.4 -> front gauche touche x=0 a t=0.4-0.12=0.28,
// front droit touche x=1 a t=1-0.4-0.12=0.48. Derniere date utilisable : 0.28.
tlim=0.4-0.12; errT=[]; x=(0:200)'/200; profT=[x,pulse04(x)];
for T=[0.05 0.1 0.15 0.2 0.25 tlim]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse04);
    ex=0.5*(pulse04(x-T)+pulse04(x+T));
    errT=[errT;T,norm(U-ex,%inf)]; profT=[profT,U];
end
assert_checktrue(max(errT(:,2))<0.02);
mprintf("Q13 centre 0.4 : front gauche au bord a t=%.2f ; erreur max jusqu''a t=%.2f : %.3e\n",tlim,tlim,max(errT(:,2)));
ecrire_csv(sortie+"impulsion_centre04_transfert_erreurs.csv","T,E_inf_vs_dAlembert",errT);
ecrire_csv(sortie+"impulsion_centre04_transfert_profils.csv","x,t0,t0.05,t0.1,t0.15,t0.2,t0.25,t0.28",profT);

// =====================================================================
// Q14 : contre-exemple controle, N=40, T=1, mode 39 perturbe
// recurrence du mode k : z^2 - q z + 1 = 0, q = 2-4 nu^2 sin^2(k pi/(2N))
// =====================================================================
[x,U,ns,Hs2,dts2,W]=ondes1d(40,1,0.8,modeperturbe);
[x,U,ni,Hi2,dti2,W]=ondes1d(40,1,1.1,modeperturbe);
qs=2-4*ns^2*sin(39*%pi/80)^2; qi=2-4*ni^2*sin(39*%pi/80)^2;
zs=max(abs(roots([1 -qs 1]))); zi=max(abs(roots([1 -qi 1])));
assert_checktrue(ns<=1 & abs(zs-1)<1d-12 & ni>1 & zi>1 & Hi2($,2)>1000);
mprintf("\nQ14 nucible=0.8 : m=%d nu=%.4f |z|max=%.4f norme finale=%.3e (stable)\n",size(Hs2,1)-1,ns,zs,Hs2($,2));
mprintf("    nucible=1.1 : m=%d nu=%.4f |z|max=%.4f norme finale=%.3e (INSTABLE, CFL violee)\n",size(Hi2,1)-1,ni,zi,Hi2($,2));
// Reference continue bornee (CM) : u=cos(pi t)sin(pi x)+1e-6 cos(39 pi t)sin(39 pi x),
// donc |u| <= 1+1e-6 pour tout t. Une norme qui oscille sans depasser cette borne
// n'est pas une instabilite ; une norme qui la depasse largement en est une.
xr=(0:40)'/40; refS=zeros(size(Hs2,1),1); refI=zeros(size(Hi2,1),1);
for j=1:size(Hs2,1); t=Hs2(j,1); refS(j)=norm(cos(%pi*t)*sin(%pi*xr)+1d-6*cos(39*%pi*t)*sin(39*%pi*xr),%inf); end
for j=1:size(Hi2,1); t=Hi2(j,1); refI(j)=norm(cos(%pi*t)*sin(%pi*xr)+1d-6*cos(39*%pi*t)*sin(39*%pi*xr),%inf); end
borne=1+1d-6;
assert_checktrue(max(Hs2(:,2))<=borne+1d-3 & max(Hi2(:,2))>1000*borne);
mprintf("    reference continue : norme <= %.6f ; stable max=%.4f (reste sous la borne) ; instable max=%.3e (depasse la borne)\n",borne,max(Hs2(:,2)),max(Hi2(:,2)));

mprintf("\nTP03_OK : tous les tests passent. Resultats dans %s\n",sortie);

// =====================================================================
// Figures (seulement avec interface graphique)
// =====================================================================
if GRAPHIQUES then
    // (1) Poisson : erreur vs h, pente 2
    f1=scf(1); clf();
    plot(tab(:,2),tab(:,3),"bo-"); plot(tab(:,2),tab(1,3)*(tab(:,2)/tab(1,2)).^2,"k--");
    a=gca(); a.log_flags="ll"; xgrid();
    legend(["E_inf mesuree";"pente 2 (reference)"],2);
    xtitle("Fig. 1 - Poisson : erreur maximale en fonction de h","h","E_inf");
    xs2png(f1,sortie+"fig1_poisson_convergence.png");
    // (2) FTCS stable / instable
    f2=scf(2); clf();
    plot(Hs(:,1),Hs(:,2),"g-"); plot(Hi(:,1),Hi(:,2),"r-");
    a=gca(); a.log_flags="nl"; xgrid();
    legend(["stable r=0.4";"INSTABLE r=0.597 (contre-exemple)"],2);
    xtitle("Fig. 2 - FTCS : norme maximale (echelle log)","t","norme max");
    xs2png(f2,sortie+"fig2_ftcs_stabilite.png");
    // (3) Profils de diffusion + reference au temps final
    f3=scf(3); clf();
    plot(profils(:,1),profils(:,2),"k-"); plot(profils(:,1),profils(:,3),"b-");
    plot(profils(:,1),profils(:,4),"g-"); plot(profils(:,1),profils(:,5),"r-");
    plot(profils(:,1),profils(:,6),"ro");
    legend(["t=0";"t=0.025";"t=0.05";"t=0.1";"exacte t=0.1"],1); xgrid();
    xtitle("Fig. 3 - Diffusion FTCS (N=20, r=0.4)","x","u");
    xs2png(f3,sortie+"fig3_profils_chaleur.png");
    // (4) Ondes : convergence et profils du mode
    f4=scf(4); clf();
    subplot(1,2,1);
    plot(tabO(:,2),tabO(:,5),"bo-"); plot(tabO(:,2),tabO(1,5)*(tabO(:,2)/tabO(1,2)).^2,"k--");
    a=gca(); a.log_flags="ll"; xgrid();
    legend(["E_inf";"pente 2"],2); xtitle("Convergence du mode (T=0.4)","h","E_inf");
    subplot(1,2,2);
    plot(profO(:,1),profO(:,2),"k-"); plot(profO(:,1),profO(:,3),"b-");
    plot(profO(:,1),profO(:,4),"g-"); plot(profO(:,1),profO(:,5),"r-");
    legend(["t=0";"t=0.25";"t=0.5";"t=0.75"],1); xgrid(); xtitle("Mode propre, N=80","x","u");
    xs2png(f4,sortie+"fig4_ondes_convergence_mode.png");
    // (5) Impulsion et reference de d'Alembert
    f5=scf(5); clf();
    plot(profP(:,1),profP(:,2),"k-"); plot(profP(:,1),profP(:,3),"b-");
    plot(profP(:,1),profP(:,4),"g-"); plot(profP(:,1),profP(:,5),"m-");
    plot(profP(:,1),profP(:,6),"r-");
    plot(refP(:,1),refP(:,3:6),"k--");
    legend(["t=0";"t=0.05";"t=0.1";"t=0.15";"t=0.2";"d''Alembert"],1); xgrid();
    xtitle("Fig. 5 - Impulsion (N=200, nu=0.8) et reference de d''Alembert","x","u");
    xs2png(f5,sortie+"fig5_ondes_impulsion.png");
    // (6) Ondes stable / instable
    f6=scf(6); clf();
    plot(Hs2(:,1),Hs2(:,2),"g-"); plot(Hi2(:,1),Hi2(:,2),"r-"); plot(Hs2(:,1),refS,"k--");
    a=gca(); a.log_flags="nl"; xgrid();
    legend(["stable nu=0.8";"INSTABLE nu=1.081 (contre-exemple)";"reference continue (CM)"],2);
    xtitle("Fig. 6 - Ondes : norme maximale (echelle log)","t","norme max");
    xs2png(f6,sortie+"fig6_ondes_stabilite.png");
    mprintf("TP03_FIGURES_OK\n");
end
