module mfi_lapack_gejsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEJSV.
!> Supports s, d.
!> See also:
!> [[f77_gejsv:sgejsv]], [[f77_gejsv:dgejsv]].
interface mfi_gejsv
    module procedure :: mfi_sgejsv
    module procedure :: mfi_dgejsv
end interface

contains

!> Modern interface for [[f77_gejsv:f77_gejsv]].
!> See also: [[mfi_gejsv]], [[f77_gejsv]].
!> Computes the singular value decomposition \( A = U \Sigma V^T \) of a
!> real `m x n` matrix (`m >= n`) with the preconditioned Jacobi method,
!> returning the singular values in descending order in `sva` and,
!> optionally, the left (`u`, thin `m x n`) and right (`v`, `n x n`)
!> singular vectors.
!>
!> `joba` (default `'C'`) selects the accuracy and range mode (see LAPACK:
!> `'C'`, `'E'`, `'F'`, `'G'`, `'A'` or `'R'`), `jobr` (default `'R'`) the
!> rank-revealing preconditioning (`'R'` or `'N'`), `jobt` (default `'N'`)
!> the transposition heuristic (`'T'` or `'N'`) and `jobp` (default `'N'`)
!> the perturbation (`'P'` or `'N'`).
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the Jacobi iteration did not converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgejsv(a, sva, joba, jobr, jobt, jobp, u, v, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: sva(:)
    character, intent(in), optional :: joba
    character :: local_joba
    character, intent(in), optional :: jobr
    character :: local_jobr
    character, intent(in), optional :: jobt
    character :: local_jobt
    character, intent(in), optional :: jobp
    character :: local_jobp
    real(REAL32), intent(out), optional, target :: u(:,:), v(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobv
    logical :: own_u, own_v
    integer :: m, n, lda, ldu, ldv, lwork, allocation_status, deallocation_status
    real(REAL32), target :: l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_u(:,:), local_v(:,:), work(:)
    integer, pointer :: iwork(:)
    own_u = .false.
    own_v = .false.
    local_u => null()
    local_v => null()
    work => null()
    iwork => null()
    allocation_status = 0
    local_info = 0
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (m < n) then
        local_info = -1001
        goto 404
    end if
    if (size(sva) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(joba)) then
        local_joba = joba
    else
        local_joba = 'C'
    end if
    if (present(jobr)) then
        local_jobr = jobr
    else
        local_jobr = 'R'
    end if
    if (present(jobt)) then
        local_jobt = jobt
    else
        local_jobt = 'N'
    end if
    if (present(jobp)) then
        local_jobp = jobp
    else
        local_jobp = 'N'
    end if
    if (present(u)) then
        if (size(u,1) < m .or. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
        jobu = 'U'
    else if (m == n .and. (local_jobt == 'T' .or. local_jobt == 't')) then
        ! ?gejsv may transpose A and then uses the missing U as workspace
        allocate(local_u(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_u = .true.
        ldu = max(1,n)
        jobu = 'N'
    else
        local_u => l_a2
        ldu = 1
        jobu = 'N'
    end if
    if (present(v)) then
        if (size(v,1) < n .or. size(v,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_v => v
        ldv = max(1,size(v,1))
        jobv = 'V'
    else if (m == n .and. (local_jobt == 'T' .or. local_jobt == 't')) then
        ! ?gejsv may transpose A and then uses the missing V as workspace
        allocate(local_v(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_v = .true.
        ldv = max(1,n)
        jobv = 'N'
    else
        local_v => l_b2
        ldv = 1
        jobv = 'N'
    end if
    ! Generous workspace covering every JOBA/JOBU/JOBV combination
    lwork = max(2*m+n, 6*n+2*n*n, n*n+4*n, 7)
    allocate(work(max(1,lwork)), iwork(max(3,m+3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    call f77_gejsv(local_joba, jobu, jobv, local_jobr, local_jobt, local_jobp, &
                      m, n, a, lda, sva, local_u, ldu, local_v, ldv, work, lwork, iwork, local_info)

    ! Error handling
 404 continue
    if (own_u .and. associated(local_u)) deallocate(local_u, stat=deallocation_status)
    if (own_v .and. associated(local_v)) deallocate(local_v, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gejsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gejsv:f77_gejsv]].
!> See also: [[mfi_gejsv]], [[f77_gejsv]].
!> Computes the singular value decomposition \( A = U \Sigma V^T \) of a
!> real `m x n` matrix (`m >= n`) with the preconditioned Jacobi method,
!> returning the singular values in descending order in `sva` and,
!> optionally, the left (`u`, thin `m x n`) and right (`v`, `n x n`)
!> singular vectors.
!>
!> `joba` (default `'C'`) selects the accuracy and range mode (see LAPACK:
!> `'C'`, `'E'`, `'F'`, `'G'`, `'A'` or `'R'`), `jobr` (default `'R'`) the
!> rank-revealing preconditioning (`'R'` or `'N'`), `jobt` (default `'N'`)
!> the transposition heuristic (`'T'` or `'N'`) and `jobp` (default `'N'`)
!> the perturbation (`'P'` or `'N'`).
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: the Jacobi iteration did not converge);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgejsv(a, sva, joba, jobr, jobt, jobp, u, v, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: sva(:)
    character, intent(in), optional :: joba
    character :: local_joba
    character, intent(in), optional :: jobr
    character :: local_jobr
    character, intent(in), optional :: jobt
    character :: local_jobt
    character, intent(in), optional :: jobp
    character :: local_jobp
    real(REAL64), intent(out), optional, target :: u(:,:), v(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobv
    logical :: own_u, own_v
    integer :: m, n, lda, ldu, ldv, lwork, allocation_status, deallocation_status
    real(REAL64), target :: l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_u(:,:), local_v(:,:), work(:)
    integer, pointer :: iwork(:)
    own_u = .false.
    own_v = .false.
    local_u => null()
    local_v => null()
    work => null()
    iwork => null()
    allocation_status = 0
    local_info = 0
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (m < n) then
        local_info = -1001
        goto 404
    end if
    if (size(sva) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(joba)) then
        local_joba = joba
    else
        local_joba = 'C'
    end if
    if (present(jobr)) then
        local_jobr = jobr
    else
        local_jobr = 'R'
    end if
    if (present(jobt)) then
        local_jobt = jobt
    else
        local_jobt = 'N'
    end if
    if (present(jobp)) then
        local_jobp = jobp
    else
        local_jobp = 'N'
    end if
    if (present(u)) then
        if (size(u,1) < m .or. size(u,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
        jobu = 'U'
    else if (m == n .and. (local_jobt == 'T' .or. local_jobt == 't')) then
        ! ?gejsv may transpose A and then uses the missing U as workspace
        allocate(local_u(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_u = .true.
        ldu = max(1,n)
        jobu = 'N'
    else
        local_u => l_a2
        ldu = 1
        jobu = 'N'
    end if
    if (present(v)) then
        if (size(v,1) < n .or. size(v,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_v => v
        ldv = max(1,size(v,1))
        jobv = 'V'
    else if (m == n .and. (local_jobt == 'T' .or. local_jobt == 't')) then
        ! ?gejsv may transpose A and then uses the missing V as workspace
        allocate(local_v(max(1,n),max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        own_v = .true.
        ldv = max(1,n)
        jobv = 'N'
    else
        local_v => l_b2
        ldv = 1
        jobv = 'N'
    end if
    ! Generous workspace covering every JOBA/JOBU/JOBV combination
    lwork = max(2*m+n, 6*n+2*n*n, n*n+4*n, 7)
    allocate(work(max(1,lwork)), iwork(max(3,m+3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    call f77_gejsv(local_joba, jobu, jobv, local_jobr, local_jobt, local_jobp, &
                      m, n, a, lda, sva, local_u, ldu, local_v, ldv, work, lwork, iwork, local_info)

    ! Error handling
 404 continue
    if (own_u .and. associated(local_u)) deallocate(local_u, stat=deallocation_status)
    if (own_v .and. associated(local_v)) deallocate(local_v, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gejsv', local_info)
    end if
end subroutine
end module

