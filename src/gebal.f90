module mfi_lapack_gebal
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEBAL.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gebal:sgebal]], [[f77_gebal:dgebal]], [[f77_gebal:cgebal]], [[f77_gebal:zgebal]].
interface mfi_gebal
    module procedure :: mfi_sgebal
    module procedure :: mfi_dgebal
    module procedure :: mfi_cgebal
    module procedure :: mfi_zgebal
end interface

contains

!> Modern interface for [[f77_gebal:f77_gebal]].
!> See also: [[mfi_gebal]], [[f77_gebal]].
!> Balances a general matrix by permuting (isolating eigenvalues) and scaling
!> rows/columns. `job` (default `'B'`) selects permutation (`'P'`), scaling
!> (`'S'`), both (`'B'`) or none (`'N'`). `ilo`/`ihi` and `scale` (optional)
!> describe the result and are needed by `?gebak`.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (short `scale` or `a` with fewer than
!> `n` rows).
pure subroutine mfi_sgebal(a, job, scale, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    real(REAL32), intent(out), optional :: scale(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, i_stat
    real(REAL32), allocatable :: s_scale(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. (present(scale) .and. size(scale) < n)) then
        local_info = -1001
    else if (present(scale)) then
        call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, scale, local_info)
    else
        allocate(s_scale(max(1,n)), stat=i_stat)
        if (i_stat == 0) then
            call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, s_scale, local_info)
            deallocate(s_scale, stat=i_stat)
        else
            local_info = -1000
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebal:f77_gebal]].
!> See also: [[mfi_gebal]], [[f77_gebal]].
!> Balances a general matrix by permuting (isolating eigenvalues) and scaling
!> rows/columns. `job` (default `'B'`) selects permutation (`'P'`), scaling
!> (`'S'`), both (`'B'`) or none (`'N'`). `ilo`/`ihi` and `scale` (optional)
!> describe the result and are needed by `?gebak`.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (short `scale` or `a` with fewer than
!> `n` rows).
pure subroutine mfi_dgebal(a, job, scale, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    real(REAL64), intent(out), optional :: scale(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, i_stat
    real(REAL64), allocatable :: s_scale(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. (present(scale) .and. size(scale) < n)) then
        local_info = -1001
    else if (present(scale)) then
        call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, scale, local_info)
    else
        allocate(s_scale(max(1,n)), stat=i_stat)
        if (i_stat == 0) then
            call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, s_scale, local_info)
            deallocate(s_scale, stat=i_stat)
        else
            local_info = -1000
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebal:f77_gebal]].
!> See also: [[mfi_gebal]], [[f77_gebal]].
!> Balances a general matrix by permuting (isolating eigenvalues) and scaling
!> rows/columns. `job` (default `'B'`) selects permutation (`'P'`), scaling
!> (`'S'`), both (`'B'`) or none (`'N'`). `ilo`/`ihi` and `scale` (optional)
!> describe the result and are needed by `?gebak`.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (short `scale` or `a` with fewer than
!> `n` rows).
pure subroutine mfi_cgebal(a, job, scale, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    real(REAL32), intent(out), optional :: scale(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, i_stat
    real(REAL32), allocatable :: s_scale(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. (present(scale) .and. size(scale) < n)) then
        local_info = -1001
    else if (present(scale)) then
        call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, scale, local_info)
    else
        allocate(s_scale(max(1,n)), stat=i_stat)
        if (i_stat == 0) then
            call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, s_scale, local_info)
            deallocate(s_scale, stat=i_stat)
        else
            local_info = -1000
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebal', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gebal:f77_gebal]].
!> See also: [[mfi_gebal]], [[f77_gebal]].
!> Balances a general matrix by permuting (isolating eigenvalues) and scaling
!> rows/columns. `job` (default `'B'`) selects permutation (`'P'`), scaling
!> (`'S'`), both (`'B'`) or none (`'N'`). `ilo`/`ihi` and `scale` (optional)
!> describe the result and are needed by `?gebak`.
!>
!> `info` follows the LAPACK convention; MFI's errors are `-1000`
!> (allocation failure) and `-1001` (short `scale` or `a` with fewer than
!> `n` rows).
pure subroutine mfi_zgebal(a, job, scale, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional :: ilo
    integer :: local_ilo
    integer, intent(out), optional :: ihi
    integer :: local_ihi
    real(REAL64), intent(out), optional :: scale(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, i_stat
    real(REAL64), allocatable :: s_scale(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_ilo = 1
    local_ihi = n
    if (present(job)) then
        local_job = job
    else
        local_job = 'B'
    end if
    if (size(a,1) < n .or. (present(scale) .and. size(scale) < n)) then
        local_info = -1001
    else if (present(scale)) then
        call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, scale, local_info)
    else
        allocate(s_scale(max(1,n)), stat=i_stat)
        if (i_stat == 0) then
            call f77_gebal(local_job, n, a, lda, local_ilo, local_ihi, s_scale, local_info)
            deallocate(s_scale, stat=i_stat)
        else
            local_info = -1000
        end if
    end if
    if (present(ilo)) ilo = local_ilo
    if (present(ihi)) ihi = local_ihi
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gebal', local_info)
    end if
end subroutine
end module

