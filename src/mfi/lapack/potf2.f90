module mfi_lapack_potf2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for POTF2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potf2:spotf2]], [[f77_potf2:dpotf2]], [[f77_potf2:cpotf2]], [[f77_potf2:zpotf2]].
interface mfi_potf2
    module procedure :: mfi_spotf2
    module procedure :: mfi_dpotf2
    module procedure :: mfi_cpotf2
    module procedure :: mfi_zpotf2
end interface

contains

!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_spotf2(a, info, uplo)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_dpotf2(a, info, uplo)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_cpotf2(a, info, uplo)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_zpotf2(a, info, uplo)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
end module

