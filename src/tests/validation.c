/* tests/validation.c
 * Small 10x10 validation of SIR rules (standalone test).
 *
 * Build: gcc -O2 -o bin/validate tests/validation.c
 * Run:   bin/validate
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#define N 10
#define DAYS 30

typedef enum { S=0, I=1, R=2, D=3 } State;

State grid[N][N];
State nextg[N][N];
int infected_at[N][N];

int wrap(int v,int m){ if(v<0) return v+m; if(v>=m) return v-m; return v; }

void init(){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++){ grid[i][j]=S; infected_at[i][j]=-1; }
    grid[N/2][N/2] = I;
    infected_at[N/2][N/2] = 0;
    srand(42);
}

int count_neighbors(int i,int j){
    int c=0;
    for(int di=-1;di<=1;di++) for(int dj=-1;dj<=1;dj++){
        if(di==0 && dj==0) continue;
        int ni=wrap(i+di,N), nj=wrap(j+dj,N);
        if(grid[ni][nj]==I) c++;
    }
    return c;
}

void step(double beta,double gamma,double delta,int incubation,int day){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) nextg[i][j]=grid[i][j];

    for(int i=0;i<N;i++) for(int j=0;j<N;j++){
        State s=grid[i][j];
        if(s==S){
            int inf=count_neighbors(i,j);
            if(inf>0){
                double p = 1.0 - pow(1.0 - beta, inf);
                if(((double)rand()/RAND_MAX) < p){
                    nextg[i][j]=I; infected_at[i][j]=day;
                }
            }
        } else if(s==I){
            double r = (double)rand()/RAND_MAX;
            if(r < delta) nextg[i][j]=D;
            else {
                int since = day - infected_at[i][j];
                if(since >= incubation && ((double)rand()/RAND_MAX) < gamma) nextg[i][j]=R;
            }
        }
    }

    for(int i=0;i<N;i++) for(int j=0;j<N;j++) grid[i][j]=nextg[i][j];
}

void print_grid(int day){
    printf("Day %d:\n",day);
    for(int i=0;i<N;i++){
        for(int j=0;j<N;j++){
            char ch = (grid[i][j]==S)?'.':(grid[i][j]==I?'I':(grid[i][j]==R?'R':'X'));
            printf("%c ",ch);
        }
        printf("\n");
    }
}

int main(){
    double beta=0.5, gamma=0.2, delta=0.05; int incubation=7;
    init();
    print_grid(0);
    for(int d=1;d<=DAYS;d++){
        step(beta,gamma,delta,incubation,d);
        if(d%5==0) { print_grid(d); }
    }
    int s=0,i=0,r=0,dead=0;
    for(int a=0;a<N;a++) for(int b=0;b<N;b++){
        if(grid[a][b]==S) s++;
        else if(grid[a][b]==I) i++;
        else if(grid[a][b]==R) r++;
        else dead++;
    }
    printf("Final counts: S=%d I=%d R=%d D=%d (total=%d)\n", s,i,r,dead, s+i+r+dead);
    printf("Conservation test (total==100): %s\n", (s+i+r+dead==100) ? "PASS" : "FAIL");
    return 0;
}
