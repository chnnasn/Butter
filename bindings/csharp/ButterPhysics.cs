using System;
using System.Runtime.InteropServices;

namespace ButterPhysics
{
    public enum BodyType : int
    {
        Static = 0,
        Kinematic = 1,
        Dynamic = 2
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct Vec2
    {
        public float X;
        public float Y;
        public Vec2(float x, float y) { X = x; Y = y; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct Vec3
    {
        public float X;
        public float Y;
        public float Z;
        public Vec3(float x, float y, float z) { X = x; Y = y; Z = z; }
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RaycastHit2D
    {
        public int Hit;
        private uint _padding;
        public ulong BodyId;
        public Vec2 Point;
        public Vec2 Normal;
        public float Distance;
        public bool IsHit => Hit != 0;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct RaycastHit3D
    {
        public int Hit;
        private uint _padding;
        public ulong BodyId;
        public Vec3 Point;
        public Vec3 Normal;
        public float Distance;
        public bool IsHit => Hit != 0;
    }

    [StructLayout(LayoutKind.Sequential)]
    public struct StepStats
    {
        public uint BodyCount;
        public uint ActiveBodyCount;
        public uint ContactCount;
        public double StepMs;
        public double SimulationTime;
    }

    internal static class Native
    {
        private const string Lib = "butter_c";

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern IntPtr butter_version_string();

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern IntPtr butter_world2d_create(float gx, float gy);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern void butter_world2d_destroy(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern void butter_world2d_step(IntPtr world, float dt);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world2d_create_box(IntPtr world, BodyType type, float x, float y, float hx, float hy, float mass);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world2d_create_circle(IntPtr world, BodyType type, float x, float y, float radius, float mass);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_is_body_valid(IntPtr world, ulong bodyId);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_destroy_body(IntPtr world, ulong bodyId);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_get_position(IntPtr world, ulong bodyId, out Vec2 pos);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_set_position(IntPtr world, ulong bodyId, Vec2 pos);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_get_velocity(IntPtr world, ulong bodyId, out Vec2 vel);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_set_velocity(IntPtr world, ulong bodyId, Vec2 vel);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern RaycastHit2D butter_world2d_raycast(IntPtr world, Vec2 origin, Vec2 direction, float maxDistance);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world2d_state_hash(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern IntPtr butter_world2d_save_snapshot(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world2d_restore_snapshot(IntPtr world, IntPtr snapshot);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern StepStats butter_world2d_get_stats(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern IntPtr butter_world3d_create(float gx, float gy, float gz);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern void butter_world3d_destroy(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern void butter_world3d_step(IntPtr world, float dt);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world3d_create_box(IntPtr world, BodyType type, float x, float y, float z, float hx, float hy, float hz, float mass);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world3d_create_sphere(IntPtr world, BodyType type, float x, float y, float z, float radius, float mass);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_is_body_valid(IntPtr world, ulong bodyId);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_destroy_body(IntPtr world, ulong bodyId);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_get_position(IntPtr world, ulong bodyId, out Vec3 pos);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_set_position(IntPtr world, ulong bodyId, Vec3 pos);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_get_velocity(IntPtr world, ulong bodyId, out Vec3 vel);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_set_velocity(IntPtr world, ulong bodyId, Vec3 vel);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern RaycastHit3D butter_world3d_raycast(IntPtr world, Vec3 origin, Vec3 direction, float maxDistance);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern ulong butter_world3d_state_hash(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern IntPtr butter_world3d_save_snapshot(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern int butter_world3d_restore_snapshot(IntPtr world, IntPtr snapshot);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern StepStats butter_world3d_get_stats(IntPtr world);

        [DllImport(Lib, CallingConvention = CallingConvention.Cdecl)]
        internal static extern void butter_snapshot_destroy(IntPtr snapshot);
    }

    public sealed class SnapshotHandle : IDisposable
    {
        internal IntPtr Handle { get; private set; }
        internal SnapshotHandle(IntPtr handle) => Handle = handle;

        public void Dispose()
        {
            if (Handle != IntPtr.Zero)
            {
                Native.butter_snapshot_destroy(Handle);
                Handle = IntPtr.Zero;
            }
            GC.SuppressFinalize(this);
        }

        ~SnapshotHandle() => Dispose();
    }

    public sealed class World2D : IDisposable
    {
        public const ulong InvalidBodyHandle = 0UL;
        private IntPtr _handle;

        public World2D(float gravityX = 0f, float gravityY = -9.81f)
            => _handle = Native.butter_world2d_create(gravityX, gravityY);

        public static string Version => Marshal.PtrToStringUTF8(Native.butter_version_string()) ?? string.Empty;

        public void Step(float dt) => Native.butter_world2d_step(_handle, dt);
        public ulong CreateBox(BodyType type, float x, float y, float hx, float hy, float mass = 1f)
            => Native.butter_world2d_create_box(_handle, type, x, y, hx, hy, mass);
        public ulong CreateCircle(BodyType type, float x, float y, float radius, float mass = 1f)
            => Native.butter_world2d_create_circle(_handle, type, x, y, radius, mass);
        public bool IsBodyValid(ulong bodyId) => Native.butter_world2d_is_body_valid(_handle, bodyId) != 0;
        public bool DestroyBody(ulong bodyId) => Native.butter_world2d_destroy_body(_handle, bodyId) != 0;
        public bool TryGetPosition(ulong bodyId, out Vec2 pos) => Native.butter_world2d_get_position(_handle, bodyId, out pos) != 0;
        public bool SetPosition(ulong bodyId, Vec2 pos) => Native.butter_world2d_set_position(_handle, bodyId, pos) != 0;
        public bool TryGetVelocity(ulong bodyId, out Vec2 vel) => Native.butter_world2d_get_velocity(_handle, bodyId, out vel) != 0;
        public bool SetVelocity(ulong bodyId, Vec2 vel) => Native.butter_world2d_set_velocity(_handle, bodyId, vel) != 0;
        public RaycastHit2D Raycast(Vec2 origin, Vec2 direction, float maxDistance)
            => Native.butter_world2d_raycast(_handle, origin, direction, maxDistance);
        public ulong ComputeStateHash() => Native.butter_world2d_state_hash(_handle);
        public SnapshotHandle SaveSnapshot() => new SnapshotHandle(Native.butter_world2d_save_snapshot(_handle));
        public bool RestoreSnapshot(SnapshotHandle snapshot)
            => snapshot != null && Native.butter_world2d_restore_snapshot(_handle, snapshot.Handle) != 0;
        public StepStats GetStats() => Native.butter_world2d_get_stats(_handle);

        public void Dispose()
        {
            if (_handle != IntPtr.Zero)
            {
                Native.butter_world2d_destroy(_handle);
                _handle = IntPtr.Zero;
            }
            GC.SuppressFinalize(this);
        }

        ~World2D() => Dispose();
    }

    public sealed class World3D : IDisposable
    {
        public const ulong InvalidBodyHandle = 0UL;
        private IntPtr _handle;

        public World3D(float gravityX = 0f, float gravityY = -9.81f, float gravityZ = 0f)
            => _handle = Native.butter_world3d_create(gravityX, gravityY, gravityZ);

        public void Step(float dt) => Native.butter_world3d_step(_handle, dt);
        public ulong CreateBox(BodyType type, float x, float y, float z, float hx, float hy, float hz, float mass = 1f)
            => Native.butter_world3d_create_box(_handle, type, x, y, z, hx, hy, hz, mass);
        public ulong CreateSphere(BodyType type, float x, float y, float z, float radius, float mass = 1f)
            => Native.butter_world3d_create_sphere(_handle, type, x, y, z, radius, mass);
        public bool IsBodyValid(ulong bodyId) => Native.butter_world3d_is_body_valid(_handle, bodyId) != 0;
        public bool DestroyBody(ulong bodyId) => Native.butter_world3d_destroy_body(_handle, bodyId) != 0;
        public bool TryGetPosition(ulong bodyId, out Vec3 pos) => Native.butter_world3d_get_position(_handle, bodyId, out pos) != 0;
        public bool SetPosition(ulong bodyId, Vec3 pos) => Native.butter_world3d_set_position(_handle, bodyId, pos) != 0;
        public bool TryGetVelocity(ulong bodyId, out Vec3 vel) => Native.butter_world3d_get_velocity(_handle, bodyId, out vel) != 0;
        public bool SetVelocity(ulong bodyId, Vec3 vel) => Native.butter_world3d_set_velocity(_handle, bodyId, vel) != 0;
        public RaycastHit3D Raycast(Vec3 origin, Vec3 direction, float maxDistance)
            => Native.butter_world3d_raycast(_handle, origin, direction, maxDistance);
        public ulong ComputeStateHash() => Native.butter_world3d_state_hash(_handle);
        public SnapshotHandle SaveSnapshot() => new SnapshotHandle(Native.butter_world3d_save_snapshot(_handle));
        public bool RestoreSnapshot(SnapshotHandle snapshot)
            => snapshot != null && Native.butter_world3d_restore_snapshot(_handle, snapshot.Handle) != 0;
        public StepStats GetStats() => Native.butter_world3d_get_stats(_handle);

        public void Dispose()
        {
            if (_handle != IntPtr.Zero)
            {
                Native.butter_world3d_destroy(_handle);
                _handle = IntPtr.Zero;
            }
            GC.SuppressFinalize(this);
        }

        ~World3D() => Dispose();
    }
}
