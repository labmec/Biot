add_executable(Main main.cpp)
add_executable(Dynamics dynamics.cpp)
add_executable(Dynamics1D dynamics1D.cpp)
add_executable(DynamicsBar2D dynamicsBar2D.cpp)

target_link_libraries(Main PRIVATE libsource)
target_link_libraries(Dynamics PRIVATE libsource)
target_link_libraries(Dynamics1D PRIVATE libsource)
target_link_libraries(DynamicsBar2D PRIVATE libsource)
