#include "../tools/batch_initial.hpp"
#include <iostream>

int main()
{
    using namespace heat2d;
    // Include one-row partitions, uneven splits and impulses on interfaces.
    for (int ny : {4,7,11,28,513}) {
        constexpr int nx = 37;
        for (int id=1; id<=6; ++id) {
            auto ref = experiment_field(nx,ny);
            ref.set_inside(1+id*nx/7,1+(7-id)*ny/7,2.0+id);
            Field global(nx+2,ny+2);
            batch::generate(global,ny,1,id,false,false);
            if (max_difference(global,ref)!=0) return 1;
            int first = 1;
            for (int rank=0; rank<4; ++rank) {
                const int rows = ny/4 + (rank<ny%4);
                for (bool factor : {false,true}) {
                    Field slab(nx+2,rows+2);
                    batch::generate(slab,ny,first,id,true,factor);
                    for (int j=0; j<rows+2; ++j) {
                        for (int i=0; i<nx+2; ++i) {
                            const double value = (j==0 || j>rows) ? 0 : ref.at(i,first+j-1);
                            if (slab.at(i,j)!=value || slab.next()[j*(nx+2)+i]!=0)
                                throw std::runtime_error("incorrect initial slab, halo or scratch");
                        }
                    }
                }
                first += rows;
            }
        }
    }
    std::cout << "30 global inputs and 240 local slabs matched, halos and scratch zero\n";
}
