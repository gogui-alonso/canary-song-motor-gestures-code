// Stage 1: mean-field neural model (HVC/RA/nXII/PAM) -> time courses of pressure and tension gestures
// Origin: R. Alonso, PhD thesis (Univ. de Buenos Aires, 2018), Apendice 2, section 6.7.1, listing 'integral-p0-resubmission.c'.
// Companion code to Alonso, Amador & Mindlin (2016) J. Physiol. Paris 110(3):127-139, doi:10.1016/j.jphysparis.2016.12.003
// Transcribed from the thesis text; the only changes are listed in CHANGES.md. See README.md for how to run.

//-------------------------------------------
#include <stdio.h>
#include <math.h>
#include "rk4.c"
//-------------------------------------------
#define PI 3.1416
#define N_NAME1_AUX 30
//-------------------------------------------
struct Par {
                      double F; double Fdelayed; double F2; double FnXII; double rx; double ry; double rz; double rw;double rgo; double rpam;} aa;

//-------------------------------------------
void takens(int n, double v[], double dv[], double t)
{
  double x,y,z,w,go,go2,go3,pam,vtb;

  x=v[0]; y=v[1]; z=v[2]; w=v[3]; go=v[4];go2=v[5]; go3=v[6]; pam=v[7]; vtb=v[8];

   dv[0] = 250*(-x + 1/(1+exp(-(aa.rx +10*z+1.*aa.F+10*x -1.1*y )))); //RAm exc
   dv[1] = 250*(-y + 1/(1+exp(-(aa.ry +0*z+10.*x + 2*y +0.*pam))));         //RAm inh
   dv[2] = 20.*(-z + 1/(1+exp(-(aa.rz+5.*aa.Fdelayed +6.*z-3*w )))); //RA exc
   dv[3] = 20.*(-w + 1/(1+exp(-(aa.rw+.05*aa.Fdelayed+0*aa.F2+6*z+-3*w )))); //RA inh
   dv[4] = 250*(-go + 1/(1+exp(-(aa.rgo+0.1*aa.FnXII +10.*(.05*z+0.05*x-0.*y) )))); //nXII
   dv[5] = 250*(-go2 + 1/(1+exp(-(aa.rgo +10.*z) ))); //dtb derecho
   dv[6] = 250*(-go3 + 1/(1+exp(-(aa.rgo +1.*aa.FnXII) ))); //dtb izquierdo
   dv[7] = 250*(-pam + 1/(1+exp(-(aa.rpam +10.*z-10*x))));//PAM
   dv[8] = 250*(-vtb + 1/(1+exp(-(aa.rgo +10.*pam) ))); //vtb
return;
}

//-------------------------------------------
int main(){
  int i,j;
  double v[9],dt,t,phi1[3000];
//-------------------------------------------
FILE *ptr, *ptr2;
ptr=fopen("presion-tension-dtb2-dtb-vtb.p0.dat","w");
ptr2=fopen("neuronas-p0.dat","w");

  v[0] = 0.02; v[1] = 0.5; v[2] = 0.03; v[3]=0.01; v[4]=0.01; v[5]=0.01; v[6]=0.01; v[7]=0.01; v[8]=0.01;

  aa.F=0; aa.Fdelayed=0;aa.F2=0; aa.FnXII=0;
  aa.rx=-7.45;
  aa.ry=-11.5;
  aa.rz=-3.4;
  aa.rw=-7.;
  aa.rgo=-3; // garantiza que empezamos apagado
  aa.rpam=-0.;

     dt = 1/20000.0;

while(t < 4){

    aa.F=0;aa.Fdelayed=0;aa.FnXII=0;aa.F2=0.;
//EN EL PAPER LOS FnXII Y Fdelayed ESTAN NORMALIZADOS A 1, ENTONCES LOS ALFAS_FnXII Y ALFA_Fd LOS VALORES LOS MULTIPLIQUÉ POR 4 DIRECTO EN LAS ECUACIONES
                if((t>0.30)&&(t<0.32))aa.F=10;
                if((t>0.31)&&(t<0.33))aa.FnXII=10;
    if((t>0.33)&&(t<0.35))aa.Fdelayed=10;

                  if((t>0.67)&&(t<0.69))aa.F=10;



                    if((t>0.68)&&(t<0.70))aa.FnXII=10;
        if((t>0.70)&&(t<0.72))aa.Fdelayed=10;

                    if((t>1.03)&&(t<1.05))aa.F=10;
                    if((t>1.04)&&(t<1.06))aa.FnXII=10;
        if((t>1.06)&&(t<1.08))aa.Fdelayed=10;

     rk4(takens, v, 9, t, dt);
     t = t+dt;

    // printf("%lg\t%lg\n",v[7],v[4]);
                    fprintf(ptr2,"%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\n",t,v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8], aa.F,aa.Fdelayed,aa.FnXII);
                    fprintf(ptr,"%lg\t%lg\t%lg\t%lg\t%lg\n",v[0],v[4],v[5],v[6],v[8]);
    }

}
//---------------------------------------------------------------------------------------------------------------
