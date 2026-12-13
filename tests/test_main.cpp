#include <exception>
#include <iostream>

void test_vector2();
void test_particle_collision();
void test_gravity_field();
void test_sph_fluid();
void test_wave_field();
void test_simulation();
void test_rigid_body();
void test_collision();
void test_collision_response();
void test_broadphase();
void test_collision_pipeline();

int main() {
    try {
        test_vector2();
        test_particle_collision();
        test_gravity_field();
        test_sph_fluid();
        test_wave_field();
        test_simulation();
        test_rigid_body();
        test_collision();
        test_collision_response();
        test_broadphase();
        test_collision_pipeline();
        std::cout << "All PIZ engine tests passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "TEST FAILURE: " << error.what() << '\n';
        return 1;
    }
}
