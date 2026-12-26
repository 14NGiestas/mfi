module mfi_lapack_tgexc
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TGEXC.
!> Supports s, d, c, z.
!> See also:
!> [[f77_tgexc:stgexc]], [[f77_tgexc:dtgexc]], [[f77_tgexc:ctgexc]], [[f77_tgexc:ztgexc]].
interface mfi_tgexc
    module procedure :: mfi_stgexc
    module procedure :: mfi_dtgexc
    module procedure :: mfi_ctgexc
    module procedure :: mfi_ztgexc
end interface

contains

!> Modern interface for [[f77_tgexc:f77_tgexc]].
!> See also: [[mfi_tgexc]], [[f77_tgexc]].
!> Reorders the generalized Schur factorization \( (A,B) = Q (S,T) Z^H \)
!> so that the diagonal block (real) or element (complex) of `(S,T)` with
!> row index `ifst` is moved to row `ilst`.
!>
!> `a` and `b` are the quasi/upper-triangular pair (updated in place).
!> `ifst` and `ilst` are 1-based indices (inout; may be adjusted for real
!> 2x2 blocks). If `q`/`z` are present they are updated (default); pass
!> without them to skip the update.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_stgexc(a, b, ifst, ilst, q, z, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz, allocation_status
    integer :: deallocation_status
    logical :: wantq, wantz
    real(REAL32), target :: l_q(1,1), l_z(1,1)
    real(REAL32), pointer :: local_q(:,:), local_z(:,:)
    real(REAL32), pointer :: work(:)
    real(REAL32) :: work_query(1)
    integer :: lwork
    work => null()
    local_q => null()
    local_z => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    wantq = present(q)
    wantz = present(z)
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (wantq) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q; ldq = max(1,size(q,1))
    else
        local_q => l_q; ldq = 1
    end if
    if (wantz) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z; ldz = max(1,size(z,1))
    else
        local_z => l_z; ldz = 1
    end if
    call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, work_query, -1, local_info)
    if (local_info /= 0) goto 404
    lwork = max(1, max(4*n+16, int(work_query(1))))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tgexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tgexc:f77_tgexc]].
!> See also: [[mfi_tgexc]], [[f77_tgexc]].
!> Reorders the generalized Schur factorization \( (A,B) = Q (S,T) Z^H \)
!> so that the diagonal block (real) or element (complex) of `(S,T)` with
!> row index `ifst` is moved to row `ilst`.
!>
!> `a` and `b` are the quasi/upper-triangular pair (updated in place).
!> `ifst` and `ilst` are 1-based indices (inout; may be adjusted for real
!> 2x2 blocks). If `q`/`z` are present they are updated (default); pass
!> without them to skip the update.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dtgexc(a, b, ifst, ilst, q, z, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    real(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz, allocation_status
    integer :: deallocation_status
    logical :: wantq, wantz
    real(REAL64), target :: l_q(1,1), l_z(1,1)
    real(REAL64), pointer :: local_q(:,:), local_z(:,:)
    real(REAL64), pointer :: work(:)
    real(REAL64) :: work_query(1)
    integer :: lwork
    work => null()
    local_q => null()
    local_z => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    wantq = present(q)
    wantz = present(z)
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (wantq) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q; ldq = max(1,size(q,1))
    else
        local_q => l_q; ldq = 1
    end if
    if (wantz) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z; ldz = max(1,size(z,1))
    else
        local_z => l_z; ldz = 1
    end if
    call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, work_query, -1, local_info)
    if (local_info /= 0) goto 404
    lwork = max(1, max(4*n+16, int(work_query(1))))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tgexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tgexc:f77_tgexc]].
!> See also: [[mfi_tgexc]], [[f77_tgexc]].
!> Reorders the generalized Schur factorization \( (A,B) = Q (S,T) Z^H \)
!> so that the diagonal block (real) or element (complex) of `(S,T)` with
!> row index `ifst` is moved to row `ilst`.
!>
!> `a` and `b` are the quasi/upper-triangular pair (updated in place).
!> `ifst` and `ilst` are 1-based indices (inout; may be adjusted for real
!> 2x2 blocks). If `q`/`z` are present they are updated (default); pass
!> without them to skip the update.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_ctgexc(a, b, ifst, ilst, q, z, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    complex(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz, allocation_status
    logical :: wantq, wantz
    complex(REAL32), target :: l_q(1,1), l_z(1,1)
    complex(REAL32), pointer :: local_q(:,:), local_z(:,:)
    local_q => null()
    local_z => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    wantq = present(q)
    wantz = present(z)
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (wantq) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q; ldq = max(1,size(q,1))
    else
        local_q => l_q; ldq = 1
    end if
    if (wantz) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z; ldz = max(1,size(z,1))
    else
        local_z => l_z; ldz = 1
    end if
    allocation_status = 0
    if (allocation_status == 0) then
        call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tgexc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_tgexc:f77_tgexc]].
!> See also: [[mfi_tgexc]], [[f77_tgexc]].
!> Reorders the generalized Schur factorization \( (A,B) = Q (S,T) Z^H \)
!> so that the diagonal block (real) or element (complex) of `(S,T)` with
!> row index `ifst` is moved to row `ilst`.
!>
!> `a` and `b` are the quasi/upper-triangular pair (updated in place).
!> `ifst` and `ilst` are 1-based indices (inout; may be adjusted for real
!> 2x2 blocks). If `q`/`z` are present they are updated (default); pass
!> without them to skip the update.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_ztgexc(a, b, ifst, ilst, q, z, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout) :: ifst
    integer, intent(inout) :: ilst
    complex(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz, allocation_status
    logical :: wantq, wantz
    complex(REAL64), target :: l_q(1,1), l_z(1,1)
    complex(REAL64), pointer :: local_q(:,:), local_z(:,:)
    local_q => null()
    local_z => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    wantq = present(q)
    wantz = present(z)
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (wantq) then
        if (size(q,1) < n .or. size(q,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_q => q; ldq = max(1,size(q,1))
    else
        local_q => l_q; ldq = 1
    end if
    if (wantz) then
        if (size(z,1) < n .or. size(z,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_z => z; ldz = max(1,size(z,1))
    else
        local_z => l_z; ldz = 1
    end if
    allocation_status = 0
    if (allocation_status == 0) then
        call f77_tgexc(wantq, wantz, n, a, lda, b, ldb, local_q, ldq, local_z, ldz, ifst, ilst, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_tgexc', local_info)
    end if
end subroutine
end module

