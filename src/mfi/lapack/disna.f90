module mfi_lapack_disna
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for DISNA.
!> Supports s, d.
!> See also:
!> [[f77_disna:sdisna]], [[f77_disna:ddisna]].
interface mfi_disna
    module procedure :: mfi_sdisna
    module procedure :: mfi_ddisna
end interface

contains

!> Modern interface for [[f77_disna:f77_disna]].
!> See also: [[mfi_disna]], [[f77_disna]].
!> Computes reciprocal condition numbers for the eigenvectors of a real
!> symmetric or complex Hermitian matrix (`job='E'`, default) or for the
!> left/right singular vectors of a general matrix (`job='L'` or `'R'`).
!> `m` defaults to `size(d)` and `n` defaults to `m`. `info` is the LAPACK
!> exit status; MFI returns `-1001` for invalid arguments.
pure subroutine mfi_sdisna(d, sep, job, m, n, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: n
    integer :: local_n
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: k
    logical :: bad_job
    if (present(job)) then
        local_job = job
    else
        local_job = 'E'
    end if
    if (present(m)) then
        local_m = m
    else
        local_m = size(d)
    end if
    if (present(n)) then
        local_n = n
    else
        local_n = local_m
    end if
    bad_job = .false.
    select case (local_job)
    case ('E','e')
        k = local_m
    case ('L','l','R','r')
        k = min(local_m, local_n)
    case default
        k = 0
        bad_job = .true.
    end select
    if (bad_job .or. size(d) < max(0,k) .or. size(sep) < max(0,k)) then
        local_info = -1001
    else
        call f77_disna(local_job, local_m, local_n, d, sep, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_disna', local_info)
    end if
end subroutine
!> Modern interface for [[f77_disna:f77_disna]].
!> See also: [[mfi_disna]], [[f77_disna]].
!> Computes reciprocal condition numbers for the eigenvectors of a real
!> symmetric or complex Hermitian matrix (`job='E'`, default) or for the
!> left/right singular vectors of a general matrix (`job='L'` or `'R'`).
!> `m` defaults to `size(d)` and `n` defaults to `m`. `info` is the LAPACK
!> exit status; MFI returns `-1001` for invalid arguments.
pure subroutine mfi_ddisna(d, sep, job, m, n, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: n
    integer :: local_n
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: k
    logical :: bad_job
    if (present(job)) then
        local_job = job
    else
        local_job = 'E'
    end if
    if (present(m)) then
        local_m = m
    else
        local_m = size(d)
    end if
    if (present(n)) then
        local_n = n
    else
        local_n = local_m
    end if
    bad_job = .false.
    select case (local_job)
    case ('E','e')
        k = local_m
    case ('L','l','R','r')
        k = min(local_m, local_n)
    case default
        k = 0
        bad_job = .true.
    end select
    if (bad_job .or. size(d) < max(0,k) .or. size(sep) < max(0,k)) then
        local_info = -1001
    else
        call f77_disna(local_job, local_m, local_n, d, sep, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_disna', local_info)
    end if
end subroutine
end module

