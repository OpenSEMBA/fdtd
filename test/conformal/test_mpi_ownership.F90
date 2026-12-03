! Unit tests for the MPI ownership of conformal time-loop features (issue #521).
! The ownership below mimics a rank whose E/Hz sweep covers z planes [4,7] and whose
! Ez/Hx/Hy sweep covers [4,6], with neighbours below and above.

module test_mpi_ownership_tools_m
   use conformal_timestepping_m
   use FDETYPES_m, only: face_t, edge_t, FACE_X, FACE_Y, FACE_Z, EDGE_X, EDGE_Y, EDGE_Z
   implicit none

contains

   function interior_rank_ownership() result(ownership)
      type(conformal_ownership_t) :: ownership
      ownership%edge_z(:, EDGE_X) = [4, 7]
      ownership%edge_z(:, EDGE_Y) = [4, 7]
      ownership%edge_z(:, EDGE_Z) = [4, 6]
      ownership%face_z(:, FACE_X) = [4, 6]
      ownership%face_z(:, FACE_Y) = [4, 6]
      ownership%face_z(:, FACE_Z) = [4, 7]
      ownership%ghost_below = 3
      ownership%ghost_above = 7
   end function

   function new_face(i, j, k, direction) result(face)
      integer(kind=4), intent(in) :: i, j, k, direction
      type(face_t) :: face
      face%cell = [i, j, k]
      face%direction = direction
      face%is_two_sided = .true.
      face%ratio = 0.5
   end function

   function new_edge(i, j, k, direction) result(edge)
      integer(kind=4), intent(in) :: i, j, k, direction
      type(edge_t) :: edge
      edge%cell = [i, j, k]
      edge%direction = direction
      edge%is_two_sided = .true.
      edge%ratio = 0.5
   end function

end module test_mpi_ownership_tools_m

integer function test_conformal_ownership_classify_faces() bind(C) result(err)
   ! x/y faces are owned on the H sweep, kept as ghosts on the halo planes and dropped elsewhere;
   ! z faces have no ghosts.
   use test_mpi_ownership_tools_m
   implicit none
   type(conformal_ownership_t) :: ownership
   integer(kind=4) :: d

   err = 0
   ownership = interior_rank_ownership()
   do d = FACE_X, FACE_Y
      if (classifyConformalFace([1, 1, 2], d, ownership) /= CONFORMAL_FACE_DROPPED) err = err + 1
      if (classifyConformalFace([1, 1, 3], d, ownership) /= CONFORMAL_FACE_GHOST) err = err + 1
      if (classifyConformalFace([1, 1, 4], d, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
      if (classifyConformalFace([1, 1, 6], d, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
      if (classifyConformalFace([1, 1, 7], d, ownership) /= CONFORMAL_FACE_GHOST) err = err + 1
      if (classifyConformalFace([1, 1, 8], d, ownership) /= CONFORMAL_FACE_DROPPED) err = err + 1
   end do
   if (classifyConformalFace([1, 1, 3], FACE_Z, ownership) /= CONFORMAL_FACE_DROPPED) err = err + 1
   if (classifyConformalFace([1, 1, 4], FACE_Z, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
   if (classifyConformalFace([1, 1, 7], FACE_Z, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
   if (classifyConformalFace([1, 1, 8], FACE_Z, ownership) /= CONFORMAL_FACE_DROPPED) err = err + 1
end function

integer function test_conformal_ownership_classify_edges() bind(C) result(err)
   ! x/y edges are owned up to the shared plane, z edges stop one plane below it.
   use test_mpi_ownership_tools_m
   implicit none
   type(conformal_ownership_t) :: ownership

   err = 0
   ownership = interior_rank_ownership()
   if (isOwnedConformalEdge([1, 1, 3, EDGE_X], ownership)) err = err + 1
   if (.not. isOwnedConformalEdge([1, 1, 4, EDGE_X], ownership)) err = err + 1
   if (.not. isOwnedConformalEdge([1, 1, 7, EDGE_Y], ownership)) err = err + 1
   if (isOwnedConformalEdge([1, 1, 8, EDGE_Y], ownership)) err = err + 1
   if (.not. isOwnedConformalEdge([1, 1, 6, EDGE_Z], ownership)) err = err + 1
   if (isOwnedConformalEdge([1, 1, 7, EDGE_Z], ownership)) err = err + 1
end function

integer function test_conformal_ownership_serial_default() bind(C) result(err)
   ! The default ownership is the serial one: every feature is owned.
   use test_mpi_ownership_tools_m
   implicit none
   type(conformal_ownership_t) :: ownership
   integer(kind=4) :: d

   err = 0
   do d = FACE_X, FACE_Z
      if (classifyConformalFace([0, 0, -5], d, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
      if (classifyConformalFace([0, 0, 500], d, ownership) /= CONFORMAL_FACE_OWNED) err = err + 1
   end do
   do d = EDGE_X, EDGE_Z
      if (.not. isOwnedConformalEdge([0, 0, -5, d], ownership)) err = err + 1
      if (.not. isOwnedConformalEdge([0, 0, 500, d], ownership)) err = err + 1
   end do
end function

integer function test_conformal_ownership_filter() bind(C) result(err)
   ! Filtering keeps owned and ghost faces in their original order, flags the ghosts, and keeps
   ! only owned edges.
   use test_mpi_ownership_tools_m
   implicit none
   type(conformal_fields_t) :: fields
   type(conformal_ownership_t) :: ownership

   err = 0
   ownership = interior_rank_ownership()
   fields%faces = [new_face(1, 1, 7, FACE_X), new_face(1, 1, 2, FACE_Y), new_face(2, 1, 5, FACE_Y), &
                   new_face(1, 1, 8, FACE_Z), new_face(1, 2, 3, FACE_X)]
   fields%edges = [new_edge(1, 1, 7, EDGE_Z), new_edge(1, 1, 7, EDGE_X), new_edge(1, 1, 3, EDGE_Y)]

   call filterConformalFeatures(fields, ownership)

   if (size(fields%faces) /= 3) then
      err = err + 1
      return
   end if
   if (any(fields%faces(1)%cell /= [1, 1, 7])) err = err + 1
   if (any(fields%faces(2)%cell /= [2, 1, 5])) err = err + 1
   if (any(fields%faces(3)%cell /= [1, 2, 3])) err = err + 1
   if (any(fields%face_owned .neqv. [.false., .true., .false.])) err = err + 1
   if (size(fields%edges) /= 1) then
      err = err + 1
      return
   end if
   if (fields%edges(1)%direction /= EDGE_X) err = err + 1
end function

integer function test_conformal_sort_face_indices() bind(C) result(err)
   ! Face indices are ordered by direction, then z, y and x, independently of the list order.
   use test_mpi_ownership_tools_m
   implicit none
   type(face_t), dimension(4) :: faces
   integer(kind=4), dimension(4) :: indices

   err = 0
   faces = [new_face(2, 1, 7, FACE_Y), new_face(3, 1, 7, FACE_X), new_face(1, 2, 7, FACE_X), &
            new_face(1, 1, 7, FACE_X)]
   indices = [1, 2, 3, 4]
   call sortFaceIndicesByKey(faces, indices)
   if (any(indices /= [4, 2, 3, 1])) err = err + 1
end function
