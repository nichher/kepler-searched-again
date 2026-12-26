T=$(ninja -C build -t targets all | grep -oE '^(test_gridstore|test_growpatch[a-z_]*|test_normal_grid_volume|test_normal_grid_stream|test_remote_grid_file|test_grow_seg_store_mode|test_merger_sheet_lock)\b' | sort -u | tr '\n' ' '); echo "tests: $T"
cmake --build build --parallel 4 --target $T
ctest --test-dir build --no-tests=error --output-on-failure -R 'gridstore|grow|normal_grid|remote_grid|merger_sheet' | tee ctest.txt || true
