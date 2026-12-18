/* Count each primary end once. HISAT2 reports NH on mapped reads.
   Build with cc -O2 read_qc.c -o read_qc -lhts. */
#include <htslib/sam.h>
#include <inttypes.h>
#include <stdio.h>
int main(int argc, char **argv) {
    if (argc!=3) return 1;
    samFile *fp=sam_open(argv[2],"rb");
    if(!fp || hts_set_threads(fp,4)) return 2;
    sam_hdr_t *h=sam_hdr_read(fp);
    bam1_t *b=bam_init1();
    if(!h || !b || sam_hdr_nref(h)!=14) return 3;
    long long n[2][4]={{0}};
    int ret;
    while((ret=sam_read1(fp,h,b))>=0){
        int f=b->core.flag;
        if(f&(BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) continue;
        if(!(f&BAM_FPAIRED) || !(f&(BAM_FREAD1|BAM_FREAD2))) return 4;
        uint8_t *nh=bam_aux_get(b,"NH");
        int k=f&BAM_FUNMAP?0:!nh?3:bam_aux2i(nh)==1?1:2;
        n[!!(f&BAM_FREAD2)][k]++;
    }
    if(ret!=-1) return 5;
    for(int i=0;i<2;i++)printf("%s\t%d\t%lld\t%lld\t%lld\t%lld\n",argv[1],i+1,n[i][0],n[i][1],n[i][2],n[i][3]);
    bam_destroy1(b);
    sam_hdr_destroy(h);
    return sam_close(fp)!=0;
}
