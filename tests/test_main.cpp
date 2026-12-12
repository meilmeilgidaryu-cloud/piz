#include <exception>
#include <iostream>

void test_vector2();
void test_simulation();

int main() {
    try {
        test_vector2();
        test_simulation();
        std::cout << "All PIZ engine tests passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "TEST FAILURE: " << error.what() << '\n';
        return 1;
    }
}
