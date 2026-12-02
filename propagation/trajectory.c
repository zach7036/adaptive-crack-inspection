/* Full voltage trajectory using a simplicial sparse Cholesky downdate.
   The supplied pristine LL^T factor has sorted CSC columns, diagonal first.
   Node indices already use the permutation of that factor. Bus nodes are n,n+1. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

int burn_path(int n, int m, const int *a, const int *b, const int *col,
              const int *row, const double *initial, const double *strength,
              int *order, double *need)
{
    int nnz=col[n];
    double *factor=malloc(sizeof(double)*nnz);
    double *pot=malloc(sizeof(double)*(n+2));
    double *rhs=calloc(n,sizeof(double));
    double *x=calloc(n,sizeof(double));
    double *weight=malloc(sizeof(double)*m);
    int status=-1;
    if (!factor || !pot || !rhs || !x || !weight) goto finish;
    memcpy(factor,initial,sizeof(double)*nnz);
    for (int e=0; e<m; ++e) {
        weight[e]=1./strength[e];
        if (a[e]==n+1) rhs[b[e]]+=1.;
        if (b[e]==n+1) rhs[a[e]]+=1.;
    }
    pot[n]=0.; pot[n+1]=1.;
    for (int k=0; k<m; ++k) {
        memcpy(pot,rhs,sizeof(double)*n);
        for (int j=0; j<n; ++j) {
            double y=pot[j]/factor[col[j]];
            pot[j]=y;
            for (int t=col[j]+1; t<col[j+1]; ++t) pot[row[t]]-=factor[t]*y;
        }
        for (int j=n-1; j>=0; --j) {
            double y=pot[j];
            for (int t=col[j]+1; t<col[j+1]; ++t) y-=factor[t]*pot[row[t]];
            pot[j]=y/factor[col[j]];
        }
        double maximum=0., best=0.;
        int winner=-1;
        for (int e=0; e<m; ++e) if (weight[e]) {
            double drop=fabs(pot[a[e]]-pot[b[e]]);
            double score=drop*weight[e];
            if (drop>maximum) maximum=drop;
            if (score>best) { best=score; winner=e; }
        }
        if (maximum<1e-9) { status=k; goto finish; }
        if (winner<0 || !isfinite(best)) goto finish;
        order[k]=winner; need[k]=1./best; weight[winner]=0.;
        int u=a[winner], v=b[winner];
        if (u==n+1) rhs[v]-=1.;
        if (v==n+1) rhs[u]-=1.;
        if (u<n) x[u]=1.;
        if (v<n) x[v]=-1.;
        for (int j=u<v?u:v; j<n; ++j) if (x[j]!=0.) {
            double d=factor[col[j]], s=x[j]/d;
            double c2=(1.-s)*(1.+s);
            if (!(c2>0.)) { status=-2; goto finish; }
            double c=sqrt(c2);
            factor[col[j]]=d*c;
            x[j]=0.;
            for (int t=col[j]+1; t<col[j+1]; ++t) {
                int i=row[t];
                double value=(factor[t]-s*x[i])/c;
                x[i]=c*x[i]-s*value;
                factor[t]=value;
            }
        }
    }
finish:
    free(factor); free(pot); free(rhs); free(x); free(weight);
    return status;
}
