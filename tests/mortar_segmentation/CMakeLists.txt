add_executable(mortar_segmentation EXCLUDE_FROM_ALL "${CMAKE_CURRENT_LIST_DIR}/mortar_segmentation.cpp")
target_include_directories(mortar_segmentation PRIVATE "${KRATOS_SOURCE_DIR}/kratos")
target_link_libraries(mortar_segmentation PRIVATE KratosCore)
