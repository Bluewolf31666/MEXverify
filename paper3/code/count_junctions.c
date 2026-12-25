/* Counts fragments that hold each 32-nt window (or its reverse complement), at most 1 mismatch.
   usage: count windows.tsv(id<TAB>seq) min_line_mode < fasta   mode r: read records, a spot's mates count once; mode g: long sequences, total hits; mode l: print window and record name for every hit */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define K 32
#define HB 25
static uint64_t *key; static int32_t *val; static uint8_t *bf; static uint64_t M=(1ULL<<HB)-1;
static inline uint64_t mix(uint64_t x){x^=x>>31;x*=0x7fb5d329728ea185ULL;x^=x>>27;x*=0x81dadef4bc2dd44dULL;x^=x>>33;return x;}
static int code[256];
/* several windows may own one key: chain through next */
static int32_t *nxt; static int32_t *own; static long nn=0;
static void add(uint64_t k,int id){uint64_t h=mix(k),i=h&M;while(val[i]>=0&&key[i]!=k)i=(i+1)&M;
  for(int32_t c=val[i];c>=0;c=nxt[c])if(own[c]==id)return;
  own[nn]=id;nxt[nn]=val[i];val[i]=nn++;key[i]=k;h>>=30;bf[(h&0xFFFFFF)>>3]|=1<<(h&7);}
int main(int c,char**v){int g=v[2][0]!='r',ls=v[2][0]=='l';char rec[256]="";for(int i=0;i<256;i++)code[i]=-1;code['A']=code['a']=0;code['C']=code['c']=1;code['G']=code['g']=2;code['T']=code['t']=3;
 key=malloc((M+1)*8);val=malloc((M+1)*4);memset(val,-1,(M+1)*4);bf=calloc(1<<26,1);nxt=malloc(sizeof(int32_t)*24000000);own=malloc(sizeof(int32_t)*24000000);
 static char id[100000][40];int n=0;char b[4096];FILE*f=fopen(v[1],"r");
 while(fgets(b,4096,f)){char*t=strchr(b,'\t');*t++=0;strcpy(id[n],b);uint64_t w=0,r=0;for(int i=0;i<K;i++)w=w<<2|code[(int)t[i]];
  for(int i=0;i<K;i++)r=r<<2|(3-((w>>(2*i))&3));
  uint64_t z[2]={w,r};for(int s=0;s<2;s++){add(z[s],n);for(int i=0;i<K;i++)for(uint64_t d=1;d<4;d++)add(z[s]^(d<<(2*i)),n);}n++;}
 long*cnt=calloc(n,8);long*last=malloc(8L*n);for(int i=0;i<n;i++)last[i]=-1;long spot=0,reads=0;char prev[256]="";
 static char buf[1<<20];uint64_t w=0;int L=0;int cont=0;
 while(fgets(buf,sizeof buf,stdin)){int l=strlen(buf);
  if(!cont&&buf[0]=='>'){w=0;L=0;reads++;if(ls){sscanf(buf+1,"%250s",rec);}if(!g){int e=1;while(buf[e]&&buf[e]!=' '&&buf[e]!='\n'&&buf[e]!='/')e++;buf[e]=0;if(strncmp(prev,buf,250)){spot++;strncpy(prev,buf,250);}}cont=0;continue;}
  cont=buf[l-1]!='\n';
  for(int i=0;i<l;i++){int x=code[(unsigned char)buf[i]];if(buf[i]=='\n')continue;if(x<0){L=0;w=0;continue;}w=w<<2|x;if(++L<K)continue;
   uint64_t h=mix(w),q=h>>30;if(!(bf[(q&0xFFFFFF)>>3]>>(q&7)&1))continue;uint64_t j=h&M;while(val[j]>=0&&key[j]!=w)j=(j+1)&M;
   for(int32_t o=val[j];o>=0;o=nxt[o]){int k=own[o];if(ls)printf("%s\t%s\n",id[k],rec);if(g)cnt[k]++;else if(last[k]!=spot){last[k]=spot;cnt[k]++;}}}}
 printf("#fragments\t%ld\n#reads\t%ld\n",spot,reads);for(int i=0;i<n;i++)printf("%s\t%ld\n",id[i],cnt[i]);}
