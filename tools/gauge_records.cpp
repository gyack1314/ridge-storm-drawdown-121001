#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
int main(int argc,char** argv){
 if(argc!=4)return 2;
 try{
   const auto at=std::stod(argv[3]);
   std::ifstream in(argv[1]);
   std::string line;
   if(!std::getline(in,line)||!line.starts_with("case,station,channel"))return 1;
   std::cout<<line<<'\n';
   while(std::getline(in,line)){
     auto j=line.find(',');
     if(line.substr(0,j)!=argv[2])continue;
     for(int i=0;i<4;++i){j=line.find(',',j+1);if(j==std::string::npos)throw std::runtime_error("水情回条缺字段");}
     auto k=line.find(',',j+1);
     if(k!=std::string::npos&&std::stod(line.substr(j+1,k-j-1))<=at)std::cout<<line<<'\n';
   }
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
