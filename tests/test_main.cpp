#include <exception>
#include <iostream>

void test_vector2();
void test_simulation();
void test_rigid_body();
void test_collision();

int main() {
    try {
        test_vector2();
        test_simulation();
        test_rigid_body();
        test_collision();
        std::cout << "All PIZ engine tests passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "TEST FAILURE: " << error.what() << '\n';
        return 1;
    }
}
