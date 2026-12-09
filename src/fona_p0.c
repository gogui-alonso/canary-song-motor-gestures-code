// Stage 2: syrinx (two sources) + vocal-tract filter, driven by the gestures from stage 1 -> synthetic sound
// Origin: R. Alonso, PhD thesis (Univ. de Buenos Aires, 2018), Apendice 2, section 6.7.1, listing 'fona_circulo-P0-bilateral.c'.
// Companion code to Alonso, Amador & Mindlin (2016) J. Physiol. Paris 110(3):127-139, doi:10.1016/j.jphysparis.2016.12.003
// Transcribed from the thesis text; the only changes are listed in CHANGES.md. See README.md for how to run.

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "rk4.c"

#define gamma 9000            //gamma 24000

#define PI2 6.2831853
#define Nforzante 100
#define Nforzados 100
#define N_NAME1_AUX 30
#define N_NAME2_AUX 30
#define S(x) 1/(1+exp(-(x/0.015)))

#define c 35000

struct Par {
                                double A1; double A2; double A3;
                                double Ancho1; double Ancho2; double Ancho3;
                                double r;
                                double forcing1; double forcing2;
                         double RBoverLB; double s1overLG; double s1overLB; double s1overCH;
                                double LGoverLB; double RB;
                                double noise; double rdis; double kappa; double beta; double kappa2;
                                double vtb; double dtb;
        double vtb2; double dtb2; double vs;
} aa;


void takens(int n,double v[],double dv[],double t) {
     extern double PRESSURE,presion,acople;
     double x,y,i1,i2,i3,w2,x2,y2, x3, y3;

x=v[0]; y=v[1], i1=v[2], i2=v[3]; i3=v[4];x2=v[5],y2=v[6], w2=v[7];

// FUENTE 1
 dv[0]= y;
 dv[1]= aa.beta*gamma*y-1.*gamma*(x-0.)*(x-0.)*y-aa.kappa*(x+.3*x*x*x)*gamma*gamma+gamma*gamma*aa.dtb-gamma*gamma*aa.vtb;
// FILTRO
 dv[2]=i2;
 dv[3]=-aa.s1overLG*aa.s1overCH*i1-aa.rdis*(aa.s1overLB+aa.s1overLG)*i2+i3*(aa.s1overLG*aa.s1overCH-
aa.rdis*aa.RB*aa.s1overLG*aa.s1overLB)+(aa.s1overLG)*aa.forcing2+aa.rdis*aa.s1overLG*aa.s1overLB*aa.forcing1;
 dv[4]=-(1/aa.s1overLG)*aa.s1overLB*i2-aa.RB*aa.s1overLB*i3+aa.s1overLB*aa.forcing1;
// FUENTE 2
 dv[5]= y2;
 dv[6]= aa.beta*gamma*y2-1.*gamma*(x2-0.)*(x2-0.)*y2-aa.kappa2*(x2+.3*x2*x2*x2)*gamma*gamma+gamma*gamma*aa.dtb2-gamma*gamma*aa.vtb2;
 dv[7]= 0.;


        return;
}

void nombrar1_par1_par2(char *name_space1,int par1,int par2){
  sprintf(name_space1,"temp.%d.%d.dat",par1,par2);
return;
}


double PRESSURE=0.0; double presion, acople;


int main(){
    int i,j,taux,iii,ik,ikp,kk;
    int t,to,maxtau,tau1,tau2,tau3;
    double r12,r23,r21,r32,t12,t21,t23,t32,r34,t34,tiempot,tnoise,tcount;
    double *a,*bf,*bb,*cf,*cb,*df,*db;
    double ancho1,ancho2,ancho3,largo1,largo2,largo3;
    double dt, ddb,dbold,nada,atenua;
    double v[10];
    double preout;

FILE *ptr,*ptr1,*ptr2,*ptr3;
   char nombre_archivo1[N_NAME1_AUX];

for(ik=1;ik<2;ik++){
for(ikp=1;ikp<2;ikp++){

nombrar1_par1_par2(nombre_archivo1,ik,ikp);
ptr1=fopen("salida-p0-bilateral.dat","w");
ptr2=fopen("presion-tension-dtb2-dtb-vtb.p0.dat","r");
//ptr3=fopen("RA.dat","r");
ptr=fopen("p0-bilateral.dat","w");

v[0]=.000000000005;v[1]=0.00000000001;
v[2]=.000000000001;v[3]=0.00000000001;
v[4]=.000000000001;

v[5]=.0000000000045;v[6]=.000000000000001;

v[7]=0.;

aa.forcing1=0.;
aa.forcing2=0.;
tiempot=0.;
tcount=0.;
aa.noise=0;
tnoise=0;
aa.r=0.4;
aa.rdis=7000;
//atenua=ikp*5;
atenua=1;
     dt=1./(882000.0);

    to=8000*600; // dos veces el tiempo de la silaba que quiero integrar (el dt es 20 veces la frecuencia de sampleo 44100 y aca esta por 40)

    a=(double*) calloc(to,sizeof(double));
    bf=(double*) calloc(to,sizeof(double));
    bb=(double*) calloc(to,sizeof(double));
    cf=(double*) calloc(to,sizeof(double));
    cb=(double*) calloc(to,sizeof(double));

    db=(double*) calloc(to,sizeof(double));
    df=(double*) calloc(to,sizeof(double));


aa.Ancho1=0.2; aa.Ancho2=.2; aa.Ancho3=0.2;
ancho1 = aa.Ancho1; ancho2 = aa.Ancho2; ancho3 = ancho2; largo1 = 1.5; largo2 =1.5;
 largo3 = 1.0;

// largo de traquea de finch, cerca de 3.4 cm.

    r12=(ancho1-ancho2)/(ancho1+ancho2);r21=-r12;
    r23=(ancho2-ancho3)/(ancho2+ancho3);r32=-r23;
    t12=1+r12;t21=1+r21;
    t23=1+r23;t32=1+r32;

    tau1=rint(largo1/(c*dt+0.0));
    tau2=rint(largo2/(c*dt+0.0));
    tau3=rint(largo3/(c*dt+0.0));

    fprintf(stderr,"T1,T2,T3 = %d,%d,%d \n",tau1,tau2,tau3);
    maxtau=tau3;
    if(tau1>=tau2&&tau1>=tau3) maxtau=tau1;
    if(tau2>=tau1&&tau2>=tau3) maxtau=tau2;
    t=0;

    for (j=0;j<=maxtau;j++) {
      bf[j]=0;bb[j]=0;cf[j]=0;cb[j]=0;df[j]=0;db[j]=0;
    }

    t=maxtau;
    taux=0;

//aa.sloverCH=1/Ch

aa.s1overCH=(36*2.5*2/25.)*1e09; //para cerca de 2000
aa.s1overLB=1.*1e-04; // con 7, 2000, con 14, 2700




aa.s1overLG=(50*1e-03)/.5; //aqui entra, en el denominador, el parametro . 0.1 9000-0.5 4000-1 2900
aa.RB=1*1e07;

// ch, lg y lb adaptar un poco a canarios. lb, lenght beak, lg lenght glottis, Vh volume of helmholtz resonator

    while ((t<to)&&(v[1]>-50000000)){

tcount=tcount+dt;
//printf("%i\t%lg\n",kk,tcount);

     dbold=db[t];

     a[t]= (.50)* (1.01*(1.*(aa.A1*v[1]+aa.A2*v[6])))+bb[t-tau1];

// para usar una fuente, aa.A1 <> 0 y las otras cero. Para usar
// dos fuentes, aa.A1 y aa.A2 distinto de cero

     bb[t]=r12*a[t-tau1]+t21*cb[t-tau2];
     bf[t]=t12*a[t-tau1]+r21*cb[t-tau2];
     cb[t]=r23*bf[t-tau2]+t32*db[t-tau3];
     cf[t]=t23*bf[t-tau2]+r32*db[t-tau3];
     db[t]=-aa.r*cf[t-tau3];

ddb=(db[t]-dbold)/dt;
aa.forcing1=db[t];
aa.forcing2=ddb;

PRESSURE=a[t];

tiempot=tiempot+dt;

ancho1 = aa.Ancho1; ancho2 = aa.Ancho2;
r12=(ancho1-ancho2)/(ancho1+ancho2);r21=-r12;
 r23=(ancho2-ancho3)/(ancho2+ancho3);r32=-r23;
  t12=1+r12;t21=1+r21;
   t23=1+r23;t32=1+r32;


     rk4(takens,v,10,t+0.0,dt);
aa.noise=0;
preout=aa.RB*v[4];

if(taux==44) {

                                fprintf(ptr1,"%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\n",tiempot,aa.beta,aa.kappa,preout,aa.dtb,aa.vtb,aa.kappa2,aa.dtb2,aa.vtb2);
             fscanf(ptr2,"%lg\t%lg\t%lg\t%lg\t%lg\n",&aa.beta,&aa.vs,&aa.dtb2,&aa.dtb,&aa.vtb);
             aa.beta=aa.beta*2-0.;
                                aa.kappa=aa.vs*(7+22);
                                aa.dtb2=aa.dtb2*20.+7.;
                                aa.dtb=aa.dtb*40-0;
                                aa.kappa2=aa.vs*(8.5+20);
        aa.vtb=aa.vtb*40+0;


                                                      //fscanf(ptr3,"%lg\n",&aa.dtb);
                                                      // aa.dtb=aa.dtb*1.;
                                    taux=0;

                                    fprintf(ptr,"%lg\n",preout);

           }
     taux++;
     fflush(NULL);

if((tiempot>0.)&&(tiempot<4.)){
aa.noise=0.; // random term removed (aa.noise is never used by the equations)

aa.A1=1.; // low freq
aa.A2=1.; // high freq

     // MISMOS PARÁMETROS DE FILTRO QUE P2 //
     aa.r=0.4;
     aa.s1overCH=2.25e10;//(350/0.8)*1e09; //para cerca de 2000
     aa.s1overLB=1.*1e-04; // con 7, 2000, con 14, 2700
     aa.s1overLG=(0.025); //aqui entra, en el denominador, el parametro . 0.1 9000-0.5 4000-1 2900
     aa.RB=(.5)*1e07;
     aa.rdis=(50./5.)*(10000.);
     aa.noise=0.; // random term removed (aa.noise is never used by the equations)
}
    t++;
  }
   free(a);
   free(bf);
   free(bb);
   free(cf);
   free(cb);
   free(df);
   free(db);
} //el ciclo nuevo ikp
}//el ciclo nuevo ik
}
//---------------------------------------------------------------------------------------------------------------
