set(INPUT_INSTALL_PREFIX etc/refractor)
set(INPUT_INSTALL_PREFIX ${INPUT_INSTALL_PREFIX} PARENT_SCOPE)

# Create version.lua file by evaluating cmake variables and install
configure_file (
    "${CMAKE_CURRENT_SOURCE_DIR}/version.lua.in"
    "${PROJECT_BINARY_DIR}/version.lua"
)
install(FILES "${PROJECT_BINARY_DIR}/version.lua" DESTINATION ${INPUT_INSTALL_PREFIX}/config)

# The Lua configuration. The data goes into the Python package
# (bindings/python/CMakeLists.txt, refractor/framework/data).
install(DIRECTORY common/config/ DESTINATION ${INPUT_INSTALL_PREFIX}/config
    FILES_MATCHING PATTERN "*.lua")
