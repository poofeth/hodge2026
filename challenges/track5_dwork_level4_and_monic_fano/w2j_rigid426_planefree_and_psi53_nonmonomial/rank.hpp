#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
#include <stdexcept>

using Row=std::array<std::uint8_t,462>;
using Matrix=std::vector<Row>;
inline int rank13(Matrix &m){
    int r=0;
    for(int i=0;i<462 && r<int(m.size());i++){
        int k=r;
        while(k<int(m.size()) && m[k][i]==0) k++;
        if(k==int(m.size()))continue;
        std::swap(m[k],m[r]);
        int inv=1;
        while(inv*m[r][i]%13!=1)inv++;
        for(int j=i;j<462;j++)m[r][j]=m[r][j]*inv%13;
        for(int s=r+1;s<int(m.size());s++){
            int q=13-m[s][i];
            if(q==13)continue;
            for(int j=i;j<462;j++)m[s][j]=(m[s][j]+q*m[r][j])%13;
        }
        r++;
    }
    return r;
}
