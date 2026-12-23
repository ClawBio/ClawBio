// The herd's other species, in the pixels of 4 the rex is drawn in. A dino without a path is the
// rex itself (PixelRex.vue).
export interface Dino {
  readonly name: string
  readonly width: number
  readonly height: number
  readonly path?: string
  /** Drawn facing left: turned round, so that every species faces right as the rex does. */
  readonly turned?: boolean
}

export const DINOS: readonly [Dino, ...Dino[]] = [
  { name: 'T. rex', width: 144, height: 112 },
  {
    name: 'Triceratops',
    width: 152,
    height: 68,
    path: 'M116 0h4v4h-4zM56 4h24v4h-24zM112 4h8v4h-8zM48 8h52v4h-52zM112 8h8v4h-8zM44 12h80v4h-80zM40 16h112v4h-112zM36 20h116v4h-116zM32 24h100v4h-100zM28 28h108v4h-108zM24 32h112v4h-112zM20 36h84v4h-84zM116 36h24v4h-24zM16 40h16v4h-16zM44 40h60v4h-60zM124 40h16v4h-16zM4 44h20v4h-20zM44 44h56v4h-56zM124 44h16v4h-16zM0 48h8v4h-8zM44 48h20v4h-20zM80 48h20v4h-20zM132 48h4v4h-4zM40 52h24v4h-24zM80 52h20v4h-20zM40 56h8v4h-8zM56 56h8v4h-8zM80 56h8v4h-8zM92 56h8v4h-8zM36 60h8v4h-8zM60 60h8v4h-8zM80 60h8v4h-8zM96 60h8v4h-8zM40 64h8v4h-8zM64 64h8v4h-8zM84 64h8v4h-8zM96 64h8v4h-8z',
  },
  {
    name: 'Brachiosaurus',
    width: 108,
    height: 128,
    turned: true,
    path: 'M8 0h12v4h-12zM4 4h16v4h-16zM0 8h20v4h-20zM0 12h12v4h-12zM0 16h12v4h-12zM0 20h12v4h-12zM0 24h12v4h-12zM0 28h12v4h-12zM0 32h12v4h-12zM0 36h12v4h-12zM4 40h12v4h-12zM4 44h16v4h-16zM8 48h12v4h-12zM8 52h20v4h-20zM12 56h20v4h-20zM12 60h28v4h-28zM16 64h28v4h-28zM16 68h32v4h-32zM20 72h36v4h-36zM20 76h44v4h-44zM20 80h48v4h-48zM20 84h48v4h-48zM20 88h52v4h-52zM20 92h56v4h-56zM24 96h52v4h-52zM20 100h16v4h-16zM40 100h40v4h-40zM20 104h16v4h-16zM44 104h20v4h-20zM72 104h12v4h-12zM20 108h16v4h-16zM44 108h20v4h-20zM76 108h12v4h-12zM20 112h16v4h-16zM44 112h20v4h-20zM84 112h8v4h-8zM20 116h8v4h-8zM48 116h16v4h-16zM88 116h8v4h-8zM48 120h16v4h-16zM92 120h12v4h-12zM48 124h8v4h-8zM104 124h4v4h-4z',
  },
  {
    name: 'Spinosaurus',
    width: 192,
    height: 84,
    path: 'M164 0h28v4h-28zM160 4h32v4h-32zM156 8h32v4h-32zM104 12h44v4h-44zM156 12h24v4h-24zM100 16h52v4h-52zM156 16h20v4h-20zM100 20h72v4h-72zM96 24h76v4h-76zM96 28h76v4h-76zM96 32h76v4h-76zM96 36h76v4h-76zM96 40h72v4h-72zM92 44h72v4h-72zM92 48h72v4h-72zM84 52h80v4h-80zM80 56h68v4h-68zM152 56h4v4h-4zM164 56h8v4h-8zM44 60h88v4h-88zM152 60h8v4h-8zM168 60h4v4h-4zM28 64h100v4h-100zM152 64h4v4h-4zM16 68h80v4h-80zM104 68h8v4h-8zM120 68h8v4h-8zM4 72h80v4h-80zM104 72h4v4h-4zM120 72h8v4h-8zM0 76h72v4h-72zM100 76h4v4h-4zM124 76h4v4h-4zM0 80h52v4h-52zM100 80h8v4h-8zM124 80h12v4h-12z',
  },
  {
    name: 'Parasaurolophus',
    width: 152,
    height: 68,
    path: 'M40 0h44v4h-44zM24 4h72v4h-72zM12 8h96v4h-96zM120 8h12v4h-12zM0 12h112v4h-112zM128 12h12v4h-12zM40 16h76v4h-76zM136 16h8v4h-8zM52 20h72v4h-72zM132 20h16v4h-16zM56 24h92v4h-92zM60 28h92v4h-92zM60 32h80v4h-80zM68 36h68v4h-68zM72 40h60v4h-60zM72 44h8v4h-8zM84 44h8v4h-8zM100 44h20v4h-20zM68 48h8v4h-8zM84 48h8v4h-8zM100 48h16v4h-16zM64 52h8v4h-8zM84 52h4v4h-4zM100 52h8v4h-8zM112 52h4v4h-4zM64 56h4v4h-4zM84 56h8v4h-8zM100 56h4v4h-4zM112 56h4v4h-4zM64 60h4v4h-4zM88 60h4v4h-4zM100 60h4v4h-4zM112 60h8v4h-8zM64 64h8v4h-8zM88 64h8v4h-8zM100 64h4v4h-4zM112 64h8v4h-8z',
  },
  {
    name: 'Ankylosaurus',
    width: 176,
    height: 52,
    turned: true,
    path: 'M56 0h8v4h-8zM68 0h4v4h-4zM48 4h32v4h-32zM36 8h64v4h-64zM28 12h80v4h-80zM20 16h100v4h-100zM4 20h124v4h-124zM0 24h136v4h-136zM0 28h8v4h-8zM20 28h124v4h-124zM28 32h64v4h-64zM124 32h52v4h-52zM32 36h8v4h-8zM76 36h8v4h-8zM32 40h8v4h-8zM80 40h4v4h-4zM32 44h8v4h-8zM80 44h4v4h-4zM32 48h4v4h-4zM80 48h4v4h-4z',
  },
  {
    name: 'Carnotaurus',
    width: 188,
    height: 88,
    path: 'M164 0h20v4h-20zM156 4h28v4h-28zM68 8h64v4h-64zM152 8h36v4h-36zM28 12h160v4h-160zM8 16h168v4h-168zM0 20h12v4h-12zM32 20h148v4h-148zM64 24h96v4h-96zM80 28h76v4h-76zM88 32h60v4h-60zM92 36h48v4h-48zM96 40h32v4h-32zM96 44h24v4h-24zM92 48h28v4h-28zM84 52h16v4h-16zM108 52h8v4h-8zM84 56h8v4h-8zM108 56h8v4h-8zM84 60h8v4h-8zM108 60h8v4h-8zM84 64h4v4h-4zM108 64h12v4h-12zM80 68h16v4h-16zM112 68h8v4h-8zM84 72h12v4h-12zM112 72h8v4h-8zM116 76h8v4h-8zM116 80h16v4h-16zM120 84h12v4h-12z',
  },
  {
    name: 'Raptor',
    width: 160,
    height: 48,
    path: 'M136 0h16v4h-16zM132 4h24v4h-24zM104 8h56v4h-56zM24 12h116v4h-116zM4 16h40v4h-40zM80 16h56v4h-56zM0 20h32v4h-32zM96 20h36v4h-36zM100 24h32v4h-32zM100 28h8v4h-8zM112 28h16v4h-16zM96 32h8v4h-8zM112 32h12v4h-12zM100 36h4v4h-4zM112 36h4v4h-4zM100 40h8v4h-8zM100 44h8v4h-8z',
  },
]
