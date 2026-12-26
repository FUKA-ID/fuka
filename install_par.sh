cd build_release
cmake -DCMAKE_BUILD_TYPE=Release .
make -j7
cd ..
cd build_debug
cmake -DCMAKE_BUILD_TYPE=Debug .
make -j7
cd ..

