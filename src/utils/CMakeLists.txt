list(
  APPEND dales_srcs
  ${CMAKE_CURRENT_SOURCE_DIR}/modfft2d_t.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/modfft2d_cufft_t.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/modfft2d_fftpack_t.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/modfft2d_fftw_t.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/modnvtx.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/modtimer.f90
  ${CMAKE_CURRENT_SOURCE_DIR}/submodfft_factory.f90
)

if( ENABLE_FFTW )
  list(
    APPEND dales_srcs
    ${CMAKE_CURRENT_SOURCE_DIR}/modfftw_interface.f90
  )
endif()

set( dales_srcs "${dales_srcs}" PARENT_SCOPE )
