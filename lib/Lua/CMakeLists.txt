# Only in a build with Lua support (thirdparty/CMakeLists.txt)
if(HAVE_LUA)
    target_sources(refractor PRIVATE
        lua_blitz.cc
        lua_callback.cc
        lua_state.cc
        luabind_object.cc
        register_lua.cc
        l2_fp_configuration_lua.cc
    )

    target_sources(refractor_test_objects PRIVATE
        lua_state_test.cc
        lua_test.cc
        lua_configuration_fixture.cc
    )

    refractor_swig_files(EXCLUDE lua_callback.i)
else()
    message(STATUS "Lua sources will NOT be built")
endif()
