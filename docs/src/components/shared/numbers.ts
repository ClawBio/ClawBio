export const zeroToOne = (value: number): number => Math.max(0, Math.min(1, value))

export const formatCount = (value: number): string => value.toLocaleString('en-GB')
