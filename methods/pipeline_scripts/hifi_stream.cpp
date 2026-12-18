// Tee a FASTQ stream to the mapper, or a SAM stream to sort, retaining only audit fields.
#include <fstream>
#include <iostream>
#include <string>
int main(int argc, char** argv) {
    if(argc!=3) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    bool fastq=std::string(argv[1])=="fq";
    std::ofstream audit(argv[2]);
    std::string s;
    long long n=0;
    while(std::getline(std::cin,s)){
        if(fastq && n%4==0) {
            if(s.empty() || s[0]!='@') return 3;
            audit<<s.substr(1,s.find_first_of(" \t\r")-1)<<'\n';
        } else if(!fastq && s[0]!='@'){
            auto i=s.find('\t'), j=s.find('\t',i+1);
            if(i==s.npos || j==s.npos) return 4;
            audit.write(s.data(),j)<<'\n';
        }
        std::cout<<s<<'\n';
        ++n;
    }
    audit.close(); std::cout.flush();
    return (!n || std::cin.bad() || !std::cout || !audit || (fastq && n%4)) ? 5 : 0;
}
