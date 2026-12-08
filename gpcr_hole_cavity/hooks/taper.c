/* Author: Jinyu Lin
 * Affiliation: ShanghaiTech University
 * Contact: linjy2022@shanghaitech.edu.cn
 *
 * HOLE method: Smart OS, Neduvelil JG, Wang X, Wallace BA, Sansom MSP (1996).
 * HOLE: A program for the analysis of the pore dimensions of ion channel structural models.
 * Journal of Molecular Graphics 14(6):354-360, 376.
 * https://doi.org/10.1016/S0263-7855(97)00009-X
 * HOLE2 source: https://github.com/osmart/hole2
 * Upstream terms: third_party/HOLE_LICENSE (Apache-2.0).
 * InsPDE adds geometric constraints; these are not part of standard HOLE.
 */
/* Local calibration hooks for native HOLE. Geometry in Angstrom.
 * These are NEW constraints, not part of standard HOLE.
 * Do not feed cached reference paths/radii to this implementation.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static int enabled=0, mode=0, n=0, count[1000], nat=0, haveprev=0;
static double h0,dh,eq[1000][7][3],lo,hi,dz,margin,slope,lambda;
static double *xyz,*vdw,prev[3];
static int nearby[100000], nn=0;
static int pathn=0, currentj=0, nnb=0, nb[2];
static double alpha=0.,centroid[1000][2],central_sigma=0.,central_z=-2.1;
static double path[1000][3];
static double two_sided_violation(const double *p,double physical_energy);


void cust_init_(double *sample,int *atoms,double *coords,double *radii){
    FILE *f=fopen("constraints.in","r"); enabled=(f!=NULL);haveprev=0;
    nat=*atoms;xyz=coords;vdw=radii;dz=fabs(*sample);
    if(!enabled)return;
    if(fscanf(f,"%d %lf %lf %lf %lf %lf",&mode,&margin,&slope,&lambda,&lo,&hi)!=6)exit(71);
    fclose(f);f=fopen("envelope.dat","r");if(!f)exit(72);
    if(fscanf(f,"%d %lf %lf",&n,&h0,&dh)!=3||n>1000)exit(73);
    for(int j=0;j<n;j++){
        if(fscanf(f,"%d",&count[j])!=1||count[j]>7)exit(74);
        for(int k=0;k<count[j];k++)if(fscanf(f,"%lf %lf %lf",&eq[j][k][0],&eq[j][k][1],&eq[j][k][2])!=3)exit(75);
    }fclose(f);
    f=fopen("centrality.in","r");
    if(f){if(fscanf(f,"%lf %lf %lf",&alpha,&central_sigma,&central_z)<1)exit(81);fclose(f);}else alpha=0.;
    if(alpha>0.)for(int j=0;j<n;j++){
        int num=0;centroid[j][0]=centroid[j][1]=0.;
        for(int a=0;a<count[j];a++)for(int b=0;b<a;b++){
            double det=eq[j][a][0]*eq[j][b][1]-eq[j][b][0]*eq[j][a][1];
            if(fabs(det)<1e-12)continue;
            double x=(-eq[j][a][2]*eq[j][b][1]+eq[j][b][2]*eq[j][a][1])/det;
            double y=(-eq[j][a][0]*eq[j][b][2]+eq[j][b][0]*eq[j][a][2])/det;
            int ok=1;for(int k=0;k<count[j];k++)if(eq[j][k][0]*x+eq[j][k][1]*y+eq[j][k][2]>1e-7)ok=0;
            if(ok){centroid[j][0]+=x;centroid[j][1]+=y;num++;}
        }
        if(num==0)exit(82);centroid[j][0]/=num;centroid[j][1]/=num;
    }
    if(mode>=3){
        f=fopen("path.in","r");if(!f)exit(76);
        if(fscanf(f,"%d",&pathn)!=1||pathn>1000)exit(77);
        for(int j=0;j<pathn;j++)if(fscanf(f,"%lf %lf %lf",&path[j][0],&path[j][1],&path[j][2])!=3)exit(78);
        fclose(f);
    }
    printf(" CUSTOM_CONSTRAINTS mode=%d margin=%g slope=%g lambda=%g range=%g,%g\n",mode,margin,slope,lambda,lo,hi);
}
void cust_bound_(double *p,int *stop){
    *stop=enabled&&(p[1]<lo-1e-4||p[1]>hi+1e-4);
    if(!enabled||*stop||mode<3)return;
    currentj=(int)llround((p[1]-lo)/dz);
    if(currentj<0||currentj>=pathn)exit(79);
    memcpy(p,path[currentj],3*sizeof(double));
    nnb=0;if(currentj>0)nb[nnb++]=currentj-1;if(currentj+1<pathn)nb[nnb++]=currentj+1;
    nn=0;
    for(int i=0;i<nat;i++){
        int use=0;
        for(int h=0;h<nnb;h++){
            double dist=0;for(int k=0;k<3;k++){double d=xyz[3*i+k]-path[nb[h]][k];dist+=d*d;}
            double bound=vdw[i]+sqrt(slope*slope+1)*dz+1e-6;
            if(dist<=bound*bound)use=1;
        }
        if(use)nearby[nn++]=i;
    }
}
static double hull_violation(const double *p){
    int j=(int)llround((p[1]-h0)/dh);if(j<0)j=0;if(j>=n)j=n-1;
    double v=0.;
    for(int k=0;k<count[j];k++){
        double t=eq[j][k][0]*p[0]+eq[j][k][1]*p[2]+eq[j][k][2]-margin;
        if(t>v)v=t;
    }return v;
}
void cust_accept_(double *p){
    if(!enabled)return;
    FILE *log=fopen("accepted_centers.txt","a");
    fprintf(log,"%.12f %.12f %.12f\n",p[0],p[1],p[2]);fclose(log);
    if(mode>=3){int j=(int)llround((p[1]-lo)/dz);if(j>=0&&j<pathn)memcpy(path[j],p,3*sizeof(double));return;}
    memcpy(prev,p,3*sizeof(double));haveprev=1;nn=0;
    for(int i=0;i<nat;i++){
        double a=xyz[3*i]-p[0],b=xyz[3*i+1]-p[1],c=xyz[3*i+2]-p[2];
        double bound=vdw[i]+sqrt(slope*slope+1)*dz+1e-6;
        if(slope<=0||a*a+b*b+c*c<=bound*bound)nearby[nn++]=i;
    }
}
static double violation(const double *p,double physical_energy){
    if(mode>=3)return two_sided_violation(p,physical_energy);
    double v=hull_violation(p);
    if(physical_energy>0)v+=physical_energy;
    if(haveprev&&slope>0){
        double dx=p[0]-prev[0],dy=p[2]-prev[2];
        double excess=sqrt(dx*dx+dy*dy)-slope*dz;
        if(excess>0)v+=excess;
    }
    if(v>1e-8)return v;
    if(haveprev&&mode>=2){
        double u[3],len=0;
        for(int k=0;k<3;k++){u[k]=p[k]-prev[k];len+=u[k]*u[k];}
        for(int t=1;t<=3;t++){
            double q[3];for(int k=0;k<3;k++)q[k]=prev[k]+u[k]*t/4.;
            v+=hull_violation(q);
        }
        if(v>1e-8)return v;
        for(int h=0;h<nn;h++){
            int i=nearby[h];double dot=0;
            for(int k=0;k<3;k++)dot+=(xyz[3*i+k]-prev[k])*u[k];
            double t=len>1e-20?fmax(0.,fmin(1.,dot/len)):0.;double d2=0;
            for(int k=0;k<3;k++){double d=xyz[3*i+k]-prev[k]-t*u[k];d2+=d*d;}
            if(d2<vdw[i]*vdw[i]-1e-10)v+=vdw[i]-sqrt(d2);
        }
    }return v;
}
void cust_eval_(double *p,double *energy){
    if(!enabled)return;
    double v=violation(p,*energy);
    if(v>1e-8){*energy=1e4+100*v;return;}
    if(alpha>0.){
        int j=(int)llround((p[1]-h0)/dh);if(j<0)j=0;if(j>=n)j=n-1;
        double x=p[0]-centroid[j][0],y=p[2]-centroid[j][1];double w=central_sigma>0.?exp(-.5*pow((p[1]-central_z)/central_sigma,2.)):1.;*energy+=alpha*w*(x*x+y*y);
    }
    if(mode>=3){
        for(int h=0;h<nnb;h++){double x=p[0]-path[nb[h]][0],y=p[2]-path[nb[h]][2];*energy+=lambda*(x*x+y*y)/(dz*dz);}
    }else if(haveprev){double x=p[0]-prev[0],y=p[2]-prev[2];*energy+=lambda*(x*x+y*y)/(dz*dz);}
}
void cust_final_(double *p,double *energy,int *ok){
    *ok=1;if(!enabled)return;
    double r=1e20;
    for(int i=0;i<nat;i++){
        double d2=0;for(int k=0;k<3;k++){double d=p[k]-xyz[3*i+k];d2+=d*d;}
        double a=sqrt(d2)-vdw[i];if(a<r)r=a;
    }
    if(violation(p,-r)>1e-8){*ok=0;return;}
    *energy=-r; /* Output radius remains physical clearance, never the penalized score. */
}

static double two_sided_violation(const double *p,double physical_energy){
    double v=hull_violation(p);if(physical_energy>0)v+=physical_energy;
    for(int h=0;h<nnb;h++){
        const double *a=path[nb[h]];double u[3],len=0;
        for(int k=0;k<3;k++){u[k]=p[k]-a[k];len+=u[k]*u[k];}
        double excess=sqrt(u[0]*u[0]+u[2]*u[2])-slope*dz;if(excess>0)v+=excess;
        if(v>1e-8)return v;
        for(int t=1;t<=3;t++){double q[3];for(int k=0;k<3;k++)q[k]=a[k]+u[k]*t/4.;v+=hull_violation(q);}
        if(v>1e-8)return v;
        for(int k=0;k<nn;k++){
            int i=nearby[k];double dot=0;
            for(int m=0;m<3;m++)dot+=(xyz[3*i+m]-a[m])*u[m];
            double t=len>1e-20?fmax(0.,fmin(1.,dot/len)):0.,d2=0;
            for(int m=0;m<3;m++){double d=xyz[3*i+m]-a[m]-t*u[m];d2+=d*d;}
            if(d2<vdw[i]*vdw[i]-1e-10)v+=vdw[i]-sqrt(d2);
        }
    }return v;
}
