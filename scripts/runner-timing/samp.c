#define _GNU_SOURCE
#include <signal.h>
#include <sys/time.h>
#include <execinfo.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
static int fd=-1;
static void h(int s,siginfo_t*i,void*c){ void*b[130]; int n=backtrace(b,128); unsigned long o[130]; o[0]=n; for(int k=0;k<n;k++)o[k+1]=(unsigned long)b[k]; if(write(fd,o,8*(n+1))){} }
__attribute__((constructor)) static void st(void){ const char*p=getenv("SAMP_OUT"); if(!p)return; unsetenv("LD_PRELOAD");
 char m[400]; strcpy(m,p); strcat(m,".maps"); int a=open("/proc/self/maps",O_RDONLY),b=open(m,O_WRONLY|O_CREAT|O_TRUNC,0644); char q[4096]; int n; while((n=read(a,q,4096))>0) if(write(b,q,n)){} close(a);close(b);
 fd=open(p,O_WRONLY|O_CREAT|O_TRUNC|O_APPEND,0644); void*x[4]; backtrace(x,4);
 struct sigaction s; memset(&s,0,sizeof s); s.sa_sigaction=h; s.sa_flags=SA_RESTART|SA_SIGINFO|SA_ONSTACK; sigaction(SIGPROF,&s,0);
 long us=atol(getenv("SAMP_US")?:"10000"); struct itimerval t={{us/1000000,us%1000000},{us/1000000,us%1000000}}; setitimer(ITIMER_PROF,&t,0); }
