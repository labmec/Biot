add_executable(Main main.cpp)
add_executable(Dynamics dynamics.cpp)

target_link_libraries(Main PRIVATE libsource)
target_link_libraries(Dynamics PRIVATE libsource)