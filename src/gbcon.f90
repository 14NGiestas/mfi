module mfi_lapack_gbcon
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbcon:sgbcon]], [[f77_gbcon:dgbcon]], [[f77_gbcon:cgbcon]], [[f77_gbcon:zgbcon]].
interface mfi_gbcon
    module procedure :: mfi_sgbcon
    module procedure :: mfi_dgbcon
    module procedure :: mfi_cgbcon
    module procedure :: mfi_zgbcon
end interface

contains

!> Modern interface for [[f77_gbcon:f77_gbcon]].
!> See also: [[mfi_gbcon]], [[f77_gbcon]].
!> Estimates the reciprocal condition number of a general band matrix
!> from the LU factors (`ab` and `ipiv` as produced by [[mfi_gbtrf]]).
!> `anorm` is the 1-norm (or infinity-norm) of the original matrix.
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, as in
!> [[mfi_gbtrf]]; `norm` defaults to `'1'`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `norm`/`kl`/`ku`, or short
!> `ipiv`).
pure subroutine mfi_sgbcon(ab, ipiv, anorm, rcond, norm, kl, ku, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIi', local_norm) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        l_kl > ldab-1 .or. l_ku > ldab-1 .or. size(ipiv) < n) then
        local_info = -1001
    else if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_gbcon(local_norm, n, l_kl, l_ku, ab, ldab, ipiv, anorm, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbcon:f77_gbcon]].
!> See also: [[mfi_gbcon]], [[f77_gbcon]].
!> Estimates the reciprocal condition number of a general band matrix
!> from the LU factors (`ab` and `ipiv` as produced by [[mfi_gbtrf]]).
!> `anorm` is the 1-norm (or infinity-norm) of the original matrix.
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, as in
!> [[mfi_gbtrf]]; `norm` defaults to `'1'`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `norm`/`kl`/`ku`, or short
!> `ipiv`).
pure subroutine mfi_dgbcon(ab, ipiv, anorm, rcond, norm, kl, ku, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIi', local_norm) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        l_kl > ldab-1 .or. l_ku > ldab-1 .or. size(ipiv) < n) then
        local_info = -1001
    else if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,3*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(iwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_gbcon(local_norm, n, l_kl, l_ku, ab, ldab, ipiv, anorm, rcond, work, iwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbcon:f77_gbcon]].
!> See also: [[mfi_gbcon]], [[f77_gbcon]].
!> Estimates the reciprocal condition number of a general band matrix
!> from the LU factors (`ab` and `ipiv` as produced by [[mfi_gbtrf]]).
!> `anorm` is the 1-norm (or infinity-norm) of the original matrix.
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, as in
!> [[mfi_gbtrf]]; `norm` defaults to `'1'`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `norm`/`kl`/`ku`, or short
!> `ipiv`).
pure subroutine mfi_cgbcon(ab, ipiv, anorm, rcond, norm, kl, ku, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIi', local_norm) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        l_kl > ldab-1 .or. l_ku > ldab-1 .or. size(ipiv) < n) then
        local_info = -1001
    else if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_gbcon(local_norm, n, l_kl, l_ku, ab, ldab, ipiv, anorm, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbcon:f77_gbcon]].
!> See also: [[mfi_gbcon]], [[f77_gbcon]].
!> Estimates the reciprocal condition number of a general band matrix
!> from the LU factors (`ab` and `ipiv` as produced by [[mfi_gbtrf]]).
!> `anorm` is the 1-norm (or infinity-norm) of the original matrix.
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, as in
!> [[mfi_gbtrf]]; `norm` defaults to `'1'`.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid `norm`/`kl`/`ku`, or short
!> `ipiv`).
pure subroutine mfi_zgbcon(ab, ipiv, anorm, rcond, norm, kl, ku, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('1OoIi', local_norm) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        l_kl > ldab-1 .or. l_ku > ldab-1 .or. size(ipiv) < n) then
        local_info = -1001
    else if (n == 0) then
        rcond = 1.0_wp
        local_info = 0
    else if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
    else
        allocation_status = 0
        allocate(work(max(1,2*n)), stat=allocation_status)
        if (allocation_status == 0) &
            allocate(rwork(max(1,n)), stat=allocation_status)
        if (allocation_status == 0) then
            call f77_gbcon(local_norm, n, l_kl, l_ku, ab, ldab, ipiv, anorm, rcond, work, rwork, local_info)
        else
            local_info = -1000
        end if
        if (allocated(work)) deallocate(work, stat=deallocation_status)
        if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbcon', local_info)
    end if
end subroutine
end module

