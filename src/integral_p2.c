// Stage 1: mean-field neural model (HVC/RA/nXII/PAM) -> time courses of pressure and tension gestures
// Origin: R. Alonso, PhD thesis (Univ. de Buenos Aires, 2018), Apendice 2, section 6.7.2, listing 'integral-p2-resubmission.c'.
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

void takens(int n, double v[], double dv[], double t)
{
  double x,y,z,w,go,go2,go3,pam,vtb;

  x=v[0]; y=v[1]; z=v[2]; w=v[3]; go=v[4];go2=v[5]; go3=v[6]; pam=v[7]; vtb=v[8];

  dv[0] = 250*(-x + 1/(1+exp(-(aa.rx +9*z+1.*aa.F+9.85*x -5.25*y )))); //RAm exc
  dv[1] = 250*(-y + 1/(1+exp(-(aa.ry +9.45*z+9.*x + 1.6*y +0.*pam))));        //RAm inh
  dv[2] = 20.*(-z + 1/(1+exp(-(aa.rz+1.*aa.Fdelayed +5.*z-10*w )))); //RA exc
  dv[3] = 20.*(-w + 1/(1+exp(-(aa.rw+.0*aa.Fdelayed+0*aa.F2+10*z+8*w )))); //RA inh
  dv[4] = 250*(-go + 1/(1+exp(-(aa.rgo+1.*aa.FnXII +10.*(0.3*z+0.3*x-0.*y+0.*pam) )))); //nXII
  dv[5] = 250*(-go2 + 1/(1+exp(-(aa.rgo +10.*z) ))); //dtb derecho
  dv[6] = 250*(-go3 + 1/(1+exp(-(aa.rgo +1.*aa.FnXII) ))); //dtb izquierdo
  dv[7] = 250*(-pam + 1/(1+exp(-(aa.rpam +10.*z-10*x))));//PAM
  dv[8] = 250*(-vtb + 1/(1+exp(-(aa.rpam +10.*pam) ))); //vtb

return;
}

//-------------------------------------------
int main(){
  int i,j;
  double v[9],dt,t,phi1[3000];
//-------------------------------------------
FILE *ptr, *ptr2;
ptr=fopen("presion-tension-dtb2-dtb-vtb.p2.dat","w");
ptr2=fopen("neuronas-p2-new.dat","w");

  v[0] = 0.02; v[1] = 0.5; v[2] = 0.03; v[3]=0.01; v[4]=0.01; v[5]=0.01; v[6]=0.01; v[7]=0.01; v[8]=0.01;

  aa.F=0.; aa.Fdelayed=0.;aa.F2=0.; aa.FnXII=0.;
  aa.rx=-7.45;
  aa.ry=-11.5;
  aa.rz=-3.83;
  aa.rw=-7.;
  aa.rgo=-3; // garantiza que empezamos apagado
  aa.rpam=-2.;

     dt = 1/20000.0;

while(t < 4){

     aa.F=0.;aa.Fdelayed=0.;aa.FnXII=0.;aa.F2=0.;
//EN EL PAPER LOS FnXII Y Fdelayed ESTAN NORMALIZADOS A 1, ENTONCES LOS ALFAS_FnXII Y ALFA_Fd LOS VALORES LOS MULTIPLIQUÉ POR 4 DIRECTO EN LAS ECUACIONES
     if((t>0.26)&&(t<0.285))aa.F=10;
     if((t>0.27)&&(t<0.285))aa.FnXII=10;
     if((t>0.29)&&(t<0.315))aa.Fdelayed=10;
   // if((t>0.35)&&(t<0.38))aa.F2=40;

   if((t>0.38)&&(t<0.405))aa.F=10;
     if((t>0.39)&&(t<0.405))aa.FnXII=10;
     if((t>0.41)&&(t<0.435))aa.Fdelayed=10;

     if((t>0.50)&&(t<0.525))aa.F=10;
     if((t>0.51)&&(t<0.525))aa.FnXII=10;
     if((t>0.53)&&(t<0.555))aa.Fdelayed=10;

     if((t>0.62)&&(t<0.645))aa.F=10;
     if((t>0.63)&&(t<0.645))aa.FnXII=10;
     if((t>0.65)&&(t<0.675))aa.Fdelayed=10;

     if((t>0.74)&&(t<0.765))aa.F=10;
     if((t>0.75)&&(t<0.765))aa.FnXII=10;
     if((t>0.77)&&(t<0.795))aa.Fdelayed=10;

     if((t>0.86)&&(t<0.885))aa.F=10;
     if((t>0.87)&&(t<0.885))aa.FnXII=10;
     if((t>0.89)&&(t<0.915))aa.Fdelayed=10;

     if((t>0.98)&&(t<1.005))aa.F=10;
     if((t>0.99)&&(t<1.005))aa.FnXII=10;
     if((t>1.01)&&(t<1.035))aa.Fdelayed=10;

     if((t>1.10)&&(t<1.125))aa.F=10;
     if((t>1.11)&&(t<1.125))aa.FnXII=10;
     if((t>1.13)&&(t<1.155))aa.Fdelayed=10;


     if((t>1.22)&&(t<1.245))aa.F=10;
     if((t>1.23)&&(t<1.245))aa.FnXII=10;
     if((t>1.25)&&(t<1.275))aa.Fdelayed=10;


   rk4(takens, v, 9, t, dt);
   t = t+dt;





    // printf("%lg\t%lg\n",v[7],v[4]);
                    fprintf(ptr2,"%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\t%lg\n",t,v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8], aa.F,aa.Fdelayed,aa.FnXII);
                    fprintf(ptr,"%lg\t%lg\t%lg\t%lg\t%lg\n",v[0],v[4],v[5],v[6],v[8]);
    }

//-------------------------------------------

}
//---------------------------------------------------------------------------------------------------------------
