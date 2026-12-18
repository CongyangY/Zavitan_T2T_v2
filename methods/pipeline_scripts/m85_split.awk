NR%4==1 {if(substr($1,1,1)!="@") exit 2; id=substr($1,2)}
NR%4==2 {if(!size){name=sprintf("all/%04d.fa",k++);tmp=name".tmp"};print ">"id"\n"$0 >tmp; size+=length($0); n+=length($0); len=length()}
NR%4==3 && substr($0,1,1)!="+" {exit 3}
NR%4==0 {if(length()!=len)exit 4;if(size>=2000000000){close(tmp);if(system("mv "tmp" "name))exit 5;print name,NR/4,n;fflush();size=0}}
END {if(NR%4!=0 || NR<4)exit 6; if(size){close(tmp);if(system("mv "tmp" "name))exit 7;print name,NR/4,n}}
