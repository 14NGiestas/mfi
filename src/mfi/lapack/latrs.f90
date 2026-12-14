module mfi_lapack_latrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LATRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_latrs:slatrs]], [[f77_latrs:dlatrs]], [[f77_latrs:clatrs]], [[f77_latrs:zlatrs]].
interface mfi_latrs
    module procedure :: mfi_slatrs
    module procedure :: mfi_dlatrs
    module procedure :: mfi_clatrs
    module procedure :: mfi_zlatrs
end interface

contains

!> Modern interface for [[f77_latrs:f77_latrs]].
!> See also: [[mfi_latrs]], [[f77_latrs]].
!> Solves the triangular system \( A x = s b \) with `a` triangular
!> (`uplo`, `diag`) and `x` holding `b` on entry, scaling by `scale`
!> (usually `<= 1`) when needed to avoid overflow.
!>
!> `trans` (`'N'` default) may be `'T'`/`'C'` (for complex `'C'` is the
!> conjugate transpose); `normin` (`'N'` default) is `'Y'` when `cnorm`
!> (optional, length `n`) already holds column norms, otherwise they are
!> computed into `cnorm`. `normin='Y'` requires `cnorm`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, short `a`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_slatrs(a, x, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: x(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL32), intent(inout), optional :: cnorm(:)
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work_cnorm(:)
    n = size(x)
    lda = max(1,size(a,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, work_cnorm, local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latrs:f77_latrs]].
!> See also: [[mfi_latrs]], [[f77_latrs]].
!> Solves the triangular system \( A x = s b \) with `a` triangular
!> (`uplo`, `diag`) and `x` holding `b` on entry, scaling by `scale`
!> (usually `<= 1`) when needed to avoid overflow.
!>
!> `trans` (`'N'` default) may be `'T'`/`'C'` (for complex `'C'` is the
!> conjugate transpose); `normin` (`'N'` default) is `'Y'` when `cnorm`
!> (optional, length `n`) already holds column norms, otherwise they are
!> computed into `cnorm`. `normin='Y'` requires `cnorm`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, short `a`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_dlatrs(a, x, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: x(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL64), intent(inout), optional :: cnorm(:)
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work_cnorm(:)
    n = size(x)
    lda = max(1,size(a,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, work_cnorm, local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latrs:f77_latrs]].
!> See also: [[mfi_latrs]], [[f77_latrs]].
!> Solves the triangular system \( A x = s b \) with `a` triangular
!> (`uplo`, `diag`) and `x` holding `b` on entry, scaling by `scale`
!> (usually `<= 1`) when needed to avoid overflow.
!>
!> `trans` (`'N'` default) may be `'T'`/`'C'` (for complex `'C'` is the
!> conjugate transpose); `normin` (`'N'` default) is `'Y'` when `cnorm`
!> (optional, length `n`) already holds column norms, otherwise they are
!> computed into `cnorm`. `normin='Y'` requires `cnorm`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, short `a`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_clatrs(a, x, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(inout) :: x(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL32), intent(inout), optional :: cnorm(:)
    real(REAL32), intent(out), optional :: scale
    real(REAL32) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work_cnorm(:)
    n = size(x)
    lda = max(1,size(a,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, work_cnorm, local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_latrs:f77_latrs]].
!> See also: [[mfi_latrs]], [[f77_latrs]].
!> Solves the triangular system \( A x = s b \) with `a` triangular
!> (`uplo`, `diag`) and `x` holding `b` on entry, scaling by `scale`
!> (usually `<= 1`) when needed to avoid overflow.
!>
!> `trans` (`'N'` default) may be `'T'`/`'C'` (for complex `'C'` is the
!> conjugate transpose); `normin` (`'N'` default) is `'Y'` when `cnorm`
!> (optional, length `n`) already holds column norms, otherwise they are
!> computed into `cnorm`. `normin='Y'` requires `cnorm`.
!>
!> `info < 0` reports an illegal argument; a singular `a` yields
!> `scale = 0`.
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> selector, short `a`, or `normin='Y'` without `cnorm`).
pure subroutine mfi_zlatrs(a, x, uplo, trans, diag, normin, cnorm, scale, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(inout) :: x(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    character, intent(in), optional :: normin
    character :: local_normin
    real(REAL64), intent(inout), optional :: cnorm(:)
    real(REAL64), intent(out), optional :: scale
    real(REAL64) :: local_scale
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work_cnorm(:)
    n = size(x)
    lda = max(1,size(a,1))
    local_scale = 1.0_wp
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    if (present(normin)) then
        local_normin = normin
    else
        local_normin = 'N'
    end if
    if (index('UuLl', local_uplo) == 0 .or. index('NnTtCc', local_trans) == 0 .or. &
        index('NnUu', local_diag) == 0 .or. index('NnYy', local_normin) == 0) then
        local_info = -1001
    else if (size(a,1) < n .or. size(a,2) < n) then
        local_info = -1001
    else if (present(cnorm)) then
        if (size(cnorm) < n) then
            local_info = -1001
        else
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, cnorm, local_info)
        end if
    else if (local_normin == 'Y' .or. local_normin == 'y') then
        local_info = -1001
    else
        allocate(work_cnorm(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_latrs(local_uplo, local_trans, local_diag, local_normin, n, a, lda, x, local_scale, work_cnorm, local_info)
            deallocate(work_cnorm, stat=deallocation_status)
        else
            local_info = -1000
        end if
    end if
    if (present(scale)) scale = local_scale
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_latrs', local_info)
    end if
end subroutine
end module

