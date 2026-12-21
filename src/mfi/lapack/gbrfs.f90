module mfi_lapack_gbrfs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBRFS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbrfs:sgbrfs]], [[f77_gbrfs:dgbrfs]], [[f77_gbrfs:cgbrfs]], [[f77_gbrfs:zgbrfs]].
interface mfi_gbrfs
    module procedure :: mfi_sgbrfs
    module procedure :: mfi_dgbrfs
    module procedure :: mfi_cgbrfs
    module procedure :: mfi_zgbrfs
end interface

contains

!> Modern interface for [[f77_gbrfs:f77_gbrfs]].
!> See also: [[mfi_gbrfs]], [[f77_gbrfs]].
!> Refines the solution `x` (inout) of the band linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `afb`/`ipiv` from `mfi_gbtrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `ab` is the original band matrix (`kl+ku+1` rows) and `afb` the factor
!> (`2*kl+ku+1` rows). `kl` defaults to the difference of the two row
!> counts and `ku` to what remains of `ab`'s rows (so both are exact when
!> the arrays are exactly sized; pass them explicitly if they are not);
!> `trans` defaults to `'N'`. `ab`, `afb`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal
!> element of `afb` is zero); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgbrfs(ab, afb, b, x, ipiv, ferr, berr, trans, kl, ku, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(in) :: afb(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    local_kl = size(afb,1) - size(ab,1)
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_kl < 0 .or. local_ku < 0 .or. &
        (n > 0 .and. (size(ab,1) < local_kl+local_ku+1 .or. &
        size(afb,1) < 2*local_kl+local_ku+1)) .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbrfs(local_trans, n, local_kl, local_ku, nrhs, ab, ldab, afb, ldafb, &
                          ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbrfs:f77_gbrfs]].
!> See also: [[mfi_gbrfs]], [[f77_gbrfs]].
!> Refines the solution `x` (inout) of the band linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `afb`/`ipiv` from `mfi_gbtrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `ab` is the original band matrix (`kl+ku+1` rows) and `afb` the factor
!> (`2*kl+ku+1` rows). `kl` defaults to the difference of the two row
!> counts and `ku` to what remains of `ab`'s rows (so both are exact when
!> the arrays are exactly sized; pass them explicitly if they are not);
!> `trans` defaults to `'N'`. `ab`, `afb`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal
!> element of `afb` is zero); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgbrfs(ab, afb, b, x, ipiv, ferr, berr, trans, kl, ku, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(in) :: afb(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(ab,2)
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    local_kl = size(afb,1) - size(ab,1)
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_kl < 0 .or. local_ku < 0 .or. &
        (n > 0 .and. (size(ab,1) < local_kl+local_ku+1 .or. &
        size(afb,1) < 2*local_kl+local_ku+1)) .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,3*n)), iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbrfs(local_trans, n, local_kl, local_ku, nrhs, ab, ldab, afb, ldafb, &
                          ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbrfs:f77_gbrfs]].
!> See also: [[mfi_gbrfs]], [[f77_gbrfs]].
!> Refines the solution `x` (inout) of the band linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `afb`/`ipiv` from `mfi_gbtrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `ab` is the original band matrix (`kl+ku+1` rows) and `afb` the factor
!> (`2*kl+ku+1` rows). `kl` defaults to the difference of the two row
!> counts and `ku` to what remains of `ab`'s rows (so both are exact when
!> the arrays are exactly sized; pass them explicitly if they are not);
!> `trans` defaults to `'N'`. `ab`, `afb`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal
!> element of `afb` is zero); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgbrfs(ab, afb, b, x, ipiv, ferr, berr, trans, kl, ku, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(in) :: afb(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(out) :: ferr(:)
    real(REAL32), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    local_kl = size(afb,1) - size(ab,1)
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_kl < 0 .or. local_ku < 0 .or. &
        (n > 0 .and. (size(ab,1) < local_kl+local_ku+1 .or. &
        size(afb,1) < 2*local_kl+local_ku+1)) .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbrfs(local_trans, n, local_kl, local_ku, nrhs, ab, ldab, afb, ldafb, &
                          ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbrfs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbrfs:f77_gbrfs]].
!> See also: [[mfi_gbrfs]], [[f77_gbrfs]].
!> Refines the solution `x` (inout) of the band linear system
!> \( A X = B \) (or \( A^T X = B \) / \( A^H X = B \) for `trans='T'`/`'C'`)
!> using the LU factors `afb`/`ipiv` from `mfi_gbtrf`, and estimates the
!> componentwise relative forward (`ferr`) and backward (`berr`) error
!> bounds, one per right-hand side.
!>
!> `ab` is the original band matrix (`kl+ku+1` rows) and `afb` the factor
!> (`2*kl+ku+1` rows). `kl` defaults to the difference of the two row
!> counts and `ku` to what remains of `ab`'s rows (so both are exact when
!> the arrays are exactly sized; pass them explicitly if they are not);
!> `trans` defaults to `'N'`. `ab`, `afb`, `b` and `ipiv` are not
!> modified; `x` is refined in place.
!>
!> `info` follows the LAPACK convention (`> 0`: the i-th diagonal
!> element of `afb` is zero); MFI's own errors are `-1000` (allocation
!> failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgbrfs(ab, afb, b, x, ipiv, ferr, berr, trans, kl, ku, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(in) :: afb(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(inout) :: x(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(out) :: ferr(:)
    real(REAL64), intent(out) :: berr(:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldab, ldafb, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldafb = max(1,size(afb,1))
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    local_kl = size(afb,1) - size(ab,1)
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_kl < 0 .or. local_ku < 0 .or. &
        (n > 0 .and. (size(ab,1) < local_kl+local_ku+1 .or. &
        size(afb,1) < 2*local_kl+local_ku+1)) .or. size(afb,2) < n .or. &
        size(b,1) < n .or. size(x,1) < n .or. size(x,2) < nrhs .or. &
        size(ipiv) < n .or. size(ferr) < nrhs .or. size(berr) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n)), rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbrfs(local_trans, n, local_kl, local_ku, nrhs, ab, ldab, afb, ldafb, &
                          ipiv, b, ldb, x, ldx, ferr, berr, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbrfs', local_info)
    end if
end subroutine
end module

