#include "Node.hpp"
int main() {
    Node node(0);
    for (int i=1; i<1000; ++i) {
        node.write_state(i,1);
        assert(node.get_state(i)==1);
        node.write_state(i,0);
        assert(node.get_state(i)==0);
    }
    return 0;
}
