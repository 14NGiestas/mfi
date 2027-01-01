module mfi_lapack_lasrt
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASRT.
!> Supports s, d.
!> See also:
!> [[f77_lasrt:slasrt]], [[f77_lasrt:dlasrt]].
interface mfi_lasrt
    module procedure :: mfi_slasrt
    module procedure :: mfi_dlasrt
end interface

contains

!> Modern interface for [[f77_lasrt:f77_lasrt]].
!> See also: [[mfi_lasrt]], [[f77_lasrt]].
!> Sorts the numbers in a real array in increasing (`id='I'`, default) or
!> decreasing (`id='D'`) order.
!>
!> `info` is the LAPACK exit status; MFI returns `-1001` for invalid arguments.
pure subroutine mfi_slasrt(d, id, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    character, intent(in), optional :: id
    character :: local_id
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (present(id)) then
        local_id = id
    else
        local_id = 'I'
    end if
    if (local_id /= 'I' .and. local_id /= 'i' .and. local_id /= 'D' .and. local_id /= 'd') then
        local_info = -1001
    else
        call f77_lasrt(local_id, n, d, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lasrt', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lasrt:f77_lasrt]].
!> See also: [[mfi_lasrt]], [[f77_lasrt]].
!> Sorts the numbers in a real array in increasing (`id='I'`, default) or
!> decreasing (`id='D'`) order.
!>
!> `info` is the LAPACK exit status; MFI returns `-1001` for invalid arguments.
pure subroutine mfi_dlasrt(d, id, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    character, intent(in), optional :: id
    character :: local_id
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (present(id)) then
        local_id = id
    else
        local_id = 'I'
    end if
    if (local_id /= 'I' .and. local_id /= 'i' .and. local_id /= 'D' .and. local_id /= 'd') then
        local_info = -1001
    else
        call f77_lasrt(local_id, n, d, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lasrt', local_info)
    end if
end subroutine
end module

