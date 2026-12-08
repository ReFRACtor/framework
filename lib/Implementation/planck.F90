! ISO C binding wrapper around LIDORT_getPlanck

module planck_m

    use iso_c_binding
    use LIDORT_getPlanck_m, only :get_planckfunction, get_planckfunction_plus  

contains

    subroutine planckfunction( &
        wavenumber, temperature,   &
        bbfunc, smallv, fail_out, message_len, message_out) bind(c)

        ! Arguments
        real(kind=c_double), intent(in)       :: wavenumber
        real(kind=c_double), intent(in)       :: temperature

        real(kind=c_double), intent(out)      :: bbfunc

        integer(kind=c_int),  intent(out)     :: smallv
        logical(kind=c_bool), intent(out)     :: fail_out

        ! A little bit longer than the maximum message emitted by lidort_getplanck.f90
        integer(kind=c_int),  intent(in)     :: message_len
        character(kind=c_char), intent(inout) :: message_out(message_len)
  
        ! Local variables
        logical :: fail_lcl
        character(kind=c_char, len=message_len) :: message_lcl

        call get_planckfunction(wavenumber - 0.5d0, wavenumber + 0.5d0, temperature, &
            bbfunc, smallv, fail_lcl, message_lcl)

        ! Copy logical value manually
        fail_out = fail_lcl

        call copy_message(message_lcl, message_len, message_out)

    end subroutine

    subroutine planckfunction_plus( &
        wavenumber, temperature,   &
        bbfunc, deriv_bbfunc, smallv, fail_out, message_len, message_out) bind(c)

        ! Arguments
        real(kind=c_double), intent(in)       :: wavenumber
        real(kind=c_double), intent(in)       :: temperature

        real(kind=c_double), intent(out)      :: bbfunc
        real(kind=c_double), intent(out)      :: deriv_bbfunc

        integer(kind=c_int),  intent(out)     :: smallv
        logical(kind=c_bool), intent(out)     :: fail_out

        ! A little bit longer than the maximum message emitted by lidort_getplanck.f90
        integer(kind=c_int),  intent(in)     :: message_len
        character(kind=c_char), intent(inout) :: message_out(message_len)
  
        ! Local variables
        logical :: fail_lcl
        character(kind=c_char, len=message_len) :: message_lcl

        call get_planckfunction_plus(wavenumber - 0.5d0, wavenumber + 0.5d0, temperature, &
            bbfunc, deriv_bbfunc, smallv, fail_lcl, message_lcl)

        ! Copy logical value manually
        fail_out = fail_lcl

        call copy_message(message_lcl, message_len, message_out)

    end subroutine

    ! Copy a Fortran string into a C character array of message_len
    ! elements, NUL terminated. Assigning a string to the array would set
    ! every element to its first character and leave no NUL.
    subroutine copy_message(message_in, message_len, message_out)
        character(len=*), intent(in)          :: message_in
        integer(kind=c_int), intent(in)       :: message_len
        character(kind=c_char), intent(inout) :: message_out(message_len)
        integer :: i, n

        if (message_len < 1) return
        n = min(len_trim(message_in), message_len - 1)
        do i = 1, n
            message_out(i) = message_in(i:i)
        end do
        message_out(n + 1) = c_null_char
    end subroutine

end module planck_m
