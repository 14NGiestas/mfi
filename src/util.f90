module mfi_lapack_util
    use f77_lapack
    implicit none
contains
    pure subroutine mfi_error(name, info)
        character(*), intent(in) :: name
        integer, intent(in) :: info
        call f77_xerbla(name, abs(info))
    end subroutine
end module

